use crate::{
    ChromatogramCollector,
    KeyLike,
};
use timscentroid::rt_mapping::{
    CycleToRTMapping,
    MS1CycleIndex,
    RTIndex, // Trait needed for the index method.
};

/// Shape produced by the nested `unzip` over the collector's fragments:
/// `((fragment m/z, per-fragment intensity traces), fragment labels)`.
type UnzippedFragmentTraces = ((Vec<f64>, Vec<Vec<f32>>), Vec<String>);

/// Represents the output format for an aggregated chromatogram
/// It is pretty ugly performance-wise but I am keeping it as is because
/// we are meant to have only one for the whole runtime of the viewer.
/// and not that many in the cli (RN max == batch size) so it should be fine.
/// I can optimize it as needed but probably the biggest gain will be
/// in the logic so we keep them as buffers, so only 1 exists at a time.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct ChromatogramOutput {
    pub id: crate::models::OwnedSourceId,
    pub mobility_ook0: Option<f32>,
    pub rt_seconds: f32,
    pub precursor_mzs: Vec<f64>,
    pub fragment_mzs: Vec<f64>,
    pub precursor_intensities: Vec<Vec<f32>>,
    pub fragment_intensities: Vec<Vec<f32>>,
    pub fragment_labels: Vec<String>,
    pub retention_time_results_seconds: Vec<f32>,
}

impl ChromatogramOutput {
    /// Create a new ChromatogramOutput from a ChromatogramCollector
    /// and a reference CycleToRTMapping. The caller supplies the library row's
    /// source identifier; collectors carry only geometry and accumulated signals.
    ///
    /// In theory the original collector does not need to be mutable,
    /// but I have not implemented a nice way to iterate over
    /// the internal chromatograms without mutability yet.
    pub fn try_new<T: KeyLike + std::fmt::Display>(
        collector: &mut ChromatogramCollector<T, f32>,
        reference_cycles: &CycleToRTMapping<MS1CycleIndex>,
        source_id: crate::models::SourceId<'_>,
    ) -> Result<Self, crate::errors::DataProcessingError> {
        let mut local_non_zero_min_idx = collector.num_cycles();
        let mut local_non_zero_max_idx = 0usize;

        collector
            .iter_mut_precursors()
            .for_each(|((_idx, _mz), cmg)| {
                let slc = cmg.as_slice();
                for (i, &inten) in slc.iter().enumerate() {
                    if inten > 0.0 {
                        let abs_idx = i;
                        if abs_idx < local_non_zero_min_idx {
                            local_non_zero_min_idx = abs_idx;
                        }
                        if abs_idx > local_non_zero_max_idx {
                            local_non_zero_max_idx = abs_idx;
                        }
                    }
                }
            });

        collector
            .iter_mut_fragments()
            .for_each(|((_idx, _mz), cmg)| {
                let slc = cmg.as_slice();
                for (i, &inten) in slc.iter().enumerate() {
                    if inten > 0.0 {
                        let abs_idx = i;
                        if abs_idx < local_non_zero_min_idx {
                            local_non_zero_min_idx = abs_idx;
                        }
                        if abs_idx > local_non_zero_max_idx {
                            local_non_zero_max_idx = abs_idx;
                        }
                    }
                }
            });

        if local_non_zero_min_idx > local_non_zero_max_idx {
            return Err(crate::errors::DataProcessingError::ExpectedNonEmptyData);
        }

        let cycle_offset = collector.cycle_offset();
        let (precursor_mzs, precursor_intensities): (Vec<f64>, Vec<Vec<f32>>) = collector
            .iter_mut_precursors()
            .filter_map(|(&(_idx, mz), cmg)| {
                let out_vec = cmg
                    .try_get_slice(
                        local_non_zero_min_idx + cycle_offset,
                        local_non_zero_max_idx + 1 + cycle_offset,
                    )
                    .unwrap();

                if out_vec.iter().all(|&x| x == 0.0) {
                    return None;
                }
                Some((mz, out_vec.to_vec()))
            })
            .unzip();

        let non_zero_min_idx = local_non_zero_min_idx + collector.cycle_offset();
        let non_zero_max_idx = local_non_zero_max_idx + collector.cycle_offset();

        let ((fragment_mzs, fragment_intensities), fragment_labels): UnzippedFragmentTraces =
            collector
                .iter_mut_fragments()
                .filter_map(|(&(ref idx, mz), cmg)| {
                    let out_slc = cmg
                        .try_get_slice(non_zero_min_idx, non_zero_max_idx + 1)
                        .expect("Failed to get slice from chromatogram");
                    if out_slc.iter().all(|&x| x == 0.0) {
                        return None;
                    }
                    let out_vec = out_slc.to_vec();
                    Some(Ok::<_, crate::errors::DataProcessingError>((
                        (mz, out_vec),
                        format!("{}", idx),
                    )))
                })
                .collect::<Result<Vec<_>, crate::errors::DataProcessingError>>()?
                .into_iter()
                .unzip();

        Ok(ChromatogramOutput {
            id: source_id.to_owned_id(),
            mobility_ook0: collector.mobility.expected(),
            rt_seconds: collector.rt.center().map_or(f32::NAN, |r| r.0),
            precursor_mzs,
            fragment_mzs,
            precursor_intensities,
            fragment_intensities,
            fragment_labels,
            retention_time_results_seconds: reference_cycles
                .get_inclusive_slice(
                    MS1CycleIndex::new(non_zero_min_idx as u32)
                        ..=MS1CycleIndex::new(non_zero_max_idx as u32),
                )
                .unwrap()
                .iter()
                .map(|&x| x as f32 / 1000.0)
                .collect(),
        })
    }
}
