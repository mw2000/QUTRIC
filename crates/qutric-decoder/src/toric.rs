//! The decoder for both sectors of the toric code.

use qutric_core::ToricLattice;

use crate::{
    BatchError, Charge, ChargeWorkspace, DecodeError, DecodeMetrics, Forest, GraphDecoder, Growth,
    Parity, ShotShape, Trit,
};

/// Decodes both sectors of the toric code with perfect syndrome measurement.
///
/// A syndrome holds the L² star outcomes and then the L² plaquette outcomes. A correction holds 2L²
/// X powers and then 2L² Z powers. The optional erasure has one entry per edge and applies to both
/// sectors.
///
/// The sectors are decoded separately. That ignores the correlation between X and Z errors that Y
/// errors, and the mixed errors of qutrits, create, so accuracy under depolarizing noise is below
/// what a correlated decoder can reach.
#[derive(Clone, Debug)]
pub struct SectorsDecoder<C> {
    lattice: ToricLattice,
    /// Star outcomes to Z corrections.
    primal: GraphDecoder<C>,
    /// Plaquette outcomes to X corrections.
    dual: GraphDecoder<C>,
}

/// Toric code decoder for qubits.
pub type ToricDecoder = SectorsDecoder<Parity>;

/// Toric code decoder for qutrits.
pub type QutritToricDecoder = SectorsDecoder<Trit>;

impl<C: Charge> SectorsDecoder<C> {
    /// Builds the primal and dual graphs of a lattice.
    #[must_use]
    pub fn new(lattice: ToricLattice, growth: Growth, forest: Forest) -> Self {
        Self {
            lattice,
            primal: GraphDecoder::new(lattice.primal_graph(), growth, forest),
            dual: GraphDecoder::new(lattice.dual_graph(), growth, forest),
        }
    }

    /// The lattice this decoder serves.
    #[must_use]
    pub const fn lattice(&self) -> ToricLattice {
        self.lattice
    }

    /// Array lengths of one shot: 2L² checks, 2L² erased edges and 4L² correction entries.
    #[must_use]
    pub const fn shape(&self) -> ShotShape {
        let qubit_count = self.lattice.qubit_count();
        ShotShape {
            syndrome_len: 2 * self.lattice.checks_per_sector(),
            erasure_len: qubit_count,
            output_len: 2 * qubit_count,
        }
    }

    /// Allocates a workspace, which both sectors share.
    #[must_use]
    pub fn workspace(&self) -> ChargeWorkspace<C> {
        self.primal.workspace()
    }

    /// Writes a correction that reproduces `syndrome`. Panics if `workspace` is too small.
    ///
    /// # Errors
    ///
    /// Fails on an invalid argument or an unsatisfiable syndrome. Then ignore `correction`.
    pub fn decode(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<(), DecodeError> {
        self.decode_sectors::<false>(workspace, syndrome, erasure, correction)?;
        Ok(())
    }

    /// Like [`decode`](Self::decode), and also counts and times the work of both sectors.
    ///
    /// # Errors
    ///
    /// As for [`decode`](Self::decode).
    pub fn decode_with_metrics(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.decode_sectors::<true>(workspace, syndrome, erasure, correction)
    }

    /// Decodes `shots` rows stored one after another in each array.
    ///
    /// # Errors
    ///
    /// Stops at the first failed shot.
    pub fn decode_batch(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        corrections: &mut [u8],
    ) -> Result<(), BatchError> {
        self.shape().decode_rows(
            shots,
            syndromes,
            erasures,
            corrections,
            |syndrome, erasure, correction| self.decode(workspace, syndrome, erasure, correction),
        )
    }

    fn decode_sectors<const METRICS: bool>(
        &self,
        workspace: &mut ChargeWorkspace<C>,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        correction: &mut [u8],
    ) -> Result<DecodeMetrics, DecodeError> {
        self.shape().check_inputs::<C>(syndrome, erasure, correction)?;
        let checks = self.lattice.checks_per_sector();
        let (stars, plaquettes) = syndrome.split_at(checks);
        // The blocks are in opposite orders: stars detect Z errors, whose corrections come second.
        let (x_correction, z_correction) = correction.split_at_mut(self.lattice.qubit_count());
        assert_eq!(stars.len(), plaquettes.len());
        assert_eq!(x_correction.len(), z_correction.len());
        let z_metrics =
            self.primal.decode_checked::<METRICS>(workspace, stars, erasure, z_correction)?;
        let x_metrics = self
            .dual
            .decode_checked::<METRICS>(workspace, plaquettes, erasure, x_correction)
            .map_err(|error| match error {
                DecodeError::Unsatisfiable { check } => {
                    DecodeError::Unsatisfiable { check: check + checks }
                }
                DecodeError::Charged { check } => DecodeError::Charged { check: check + checks },
                other => other,
            })?;
        Ok(z_metrics.merge(&x_metrics))
    }
}
