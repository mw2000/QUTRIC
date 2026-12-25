//! The array lengths of one shot, and the input checks that every decoder shares.
//!
//! Each public decode call checks its inputs here, once. Past this point the arrays are trusted,
//! and a broken expectation is a bug that panics.

use crate::{BatchError, Charge, DecodeError, Input, Parity};

/// Entries in each array of one shot.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ShotShape {
    /// Entries in a syndrome.
    pub syndrome_len: usize,
    /// Entries in an erasure mask.
    pub erasure_len: usize,
    /// Entries in an output: a correction, or one flip per logical operator.
    pub output_len: usize,
}

impl ShotShape {
    /// Checks every array against its length, every outcome against the values of `C`, and every
    /// erasure entry against {0, 1}.
    ///
    /// # Errors
    ///
    /// Names the first argument that fails, and where.
    pub fn check_inputs<C: Charge>(
        &self,
        syndrome: &[u8],
        erasure: Option<&[u8]>,
        output: &[u8],
    ) -> Result<(), DecodeError> {
        Self::check_length(Input::Syndrome, syndrome, self.syndrome_len)?;
        Self::check_length(Input::Correction, output, self.output_len)?;
        Self::check_entries::<C>(Input::Syndrome, syndrome)?;
        if let Some(erasure) = erasure {
            Self::check_length(Input::Erasure, erasure, self.erasure_len)?;
            Self::check_entries::<Parity>(Input::Erasure, erasure)?;
        }
        Ok(())
    }

    /// Splits each array into `shots` rows and calls `decode` on them in order.
    ///
    /// # Errors
    ///
    /// Fails if an array does not hold `shots` rows, or with the first shot that `decode` rejects.
    pub fn decode_rows(
        &self,
        shots: usize,
        syndromes: &[u8],
        erasures: Option<&[u8]>,
        outputs: &mut [u8],
        mut decode: impl FnMut(&[u8], Option<&[u8]>, &mut [u8]) -> Result<(), DecodeError>,
    ) -> Result<(), BatchError> {
        let check_rows = |input, array: &[u8], row_len: usize| {
            Self::check_length(input, array, shots.saturating_mul(row_len))
                .map_err(BatchError::Shape)
        };
        check_rows(Input::Syndrome, syndromes, self.syndrome_len)?;
        check_rows(Input::Correction, outputs, self.output_len)?;
        if let Some(erasures) = erasures {
            check_rows(Input::Erasure, erasures, self.erasure_len)?;
        }

        #[cfg(feature = "tracing")]
        let _span = tracing::debug_span!("decode_batch", shots).entered();
        for shot in 0..shots {
            let row = |len: usize| shot * len..(shot + 1) * len;
            decode(
                &syndromes[row(self.syndrome_len)],
                erasures.map(|erasures| &erasures[row(self.erasure_len)]),
                &mut outputs[row(self.output_len)],
            )
            .map_err(|source| BatchError::Shot { shot, source })?;
        }
        Ok(())
    }

    fn check_length(input: Input, array: &[u8], expected: usize) -> Result<(), DecodeError> {
        if array.len() == expected {
            Ok(())
        } else {
            Err(DecodeError::Length { input, expected, actual: array.len() })
        }
    }

    fn check_entries<C: Charge>(input: Input, array: &[u8]) -> Result<(), DecodeError> {
        // The fold has no early exit, so it vectorizes. The search for the culprit runs only on
        // failure.
        if array.iter().fold(0, |largest, &value| value.max(largest)) <= C::POWER_MAX {
            return Ok(());
        }
        let index =
            array.iter().position(|&value| value > C::POWER_MAX).expect("some entry is too large");
        Err(C::invalid_entry(input, index, array[index]))
    }
}
