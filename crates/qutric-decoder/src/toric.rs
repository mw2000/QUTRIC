use qutric_core::ToricLattice;

use crate::{
    BatchError, DecodeError, DecodeMetrics, Growth, UnionFindDecoder, Workspace,
    decoder::{check_inputs, decode_rows},
};

/// Decodes both sectors of the toric code with perfect syndrome measurement.
///
/// A syndrome holds the L² star outcomes and then the L² plaquette outcomes. A correction holds 2L² X bits
/// and then 2L² Z bits. The optional erasure has one entry per qubit and applies to both sectors.
///
/// The sectors are decoded separately. That ignores the correlation between X and Z errors that Y errors
/// create, so accuracy under depolarizing noise is below what a correlated decoder can reach.
#[derive(Clone, Debug)]
pub struct ToricDecoder {
    lattice: ToricLattice,
    /// Star outcomes to Z corrections.
    primal: UnionFindDecoder,
    /// Plaquette outcomes to X corrections.
    dual: UnionFindDecoder,
}

impl ToricDecoder {
    /// Builds the primal and dual graphs of a lattice.
    pub fn new(lattice: ToricLattice, growth: Growth) -> Self {
        Self {
            lattice,
            primal: UnionFindDecoder::new(lattice.primal_graph(), growth),
            dual: UnionFindDecoder::new(lattice.dual_graph(), growth),
        }
    }

    /// The lattice this decoder serves.
    pub const fn lattice(&self) -> ToricLattice {
        self.lattice
    }

    /// Entries in one syndrome, 2L².
    pub const fn syndrome_len(&self) -> usize {
        2 * self.lattice.checks_per_sector()
    }

    /// Entries in one correction, 4L².
    pub const fn correction_len(&self) -> usize {
        2 * self.lattice.qubit_count()
    }

    /// Allocates a workspace, which both sectors share.
    pub fn workspace(&self) -> Workspace {
        self.primal.workspace()
    }

    /// Writes a correction that reproduces `syndrome`. If this fails, ignore the contents of `correction`.
    pub fn decode(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.decode_sectors::<false>(workspace, syndrome, erasure, correction)
            .map(|_| ())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work of both sectors.
    pub fn decode_with_metrics(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.decode_sectors::<true>(workspace, syndrome, erasure, correction)
    }

    /// Decodes `shots` rows stored one after another in each array. Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut Workspace,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        corrections: &mut [u8],
    ) -> Result<(), BatchError> {
        decode_rows(
            shots,
            (syndromes, self.syndrome_len()),
            (erasures, self.lattice.qubit_count()),
            (corrections, self.correction_len()),
            |syndrome, erasure, correction| self.decode(workspace, syndrome, erasure, correction),
        )
    }

    fn decode_sectors<const METRICS: bool>(
        &self,
        workspace: &mut Workspace,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        check_inputs(
            (syndrome, self.syndrome_len()),
            (erasure, self.lattice.qubit_count()),
            (correction, self.correction_len()),
        )?;
        let checks = self.lattice.checks_per_sector();
        let (stars, plaquettes) = syndrome.split_at(checks);
        let (x_correction, z_correction) = correction.split_at_mut(self.lattice.qubit_count());
        let z = self
            .primal
            .decode_checked::<METRICS>(workspace, stars, erasure, z_correction)?;
        let x = self
            .dual
            .decode_checked::<METRICS>(workspace, plaquettes, erasure, x_correction)
            .map_err(|error| match error {
                DecodeError::Unsatisfiable { check } => DecodeError::Unsatisfiable {
                    check: check + checks,
                },
                other => other,
            })?;
        Ok(z.merge(&x))
    }
}
