use pyo3::prelude::*;
use timsquery::OwnedTarget;
use timsquery::tinyvec::tiny_vec;

/// A query target consists of one precursor and its fragments.
///
/// NOTE: Fragment labels are `usize` only in this binding. This is a deliberate
/// simplification -- the Rust side is generic over `T: KeyLike` but we monomorphize
/// to `usize` here for a clean Python interface. Other key types (e.g. `IonAnnot`)
/// may be added in future versions.
#[pyclass(skip_from_py_object)]
#[derive(Debug, Clone)]
pub struct PyTarget {
    pub(crate) inner: OwnedTarget<usize>,
}

#[pymethods]
impl PyTarget {
    /// Create a new Target.
    ///
    /// Args:
    ///     id: Numeric source ID for this target.
    ///     precursor_mz: Monoisotopic precursor m/z.
    ///     precursor_charge: Charge state.
    ///     rt_seconds: Expected retention time on the queried acquisition, in seconds.
    ///     mobility: Expected ion mobility (1/K0), or None to search every mobility.
    ///     fragment_mzs: List of fragment m/z values.
    ///     fragment_labels: List of integer labels (one per fragment, same length as fragment_mzs).
    ///     precursor_labels: Isotope offset labels (e.g. [0, 1, -1] for M0, M+1, M-1).
    // The argument list is the Python constructor's signature.
    #[allow(clippy::too_many_arguments)]
    #[new]
    #[pyo3(signature = (id, precursor_mz, precursor_charge, rt_seconds, mobility, fragment_mzs, fragment_labels, precursor_labels=None))]
    fn new(
        id: u64,
        precursor_mz: f64,
        precursor_charge: u8,
        rt_seconds: f32,
        mobility: Option<f32>,
        fragment_mzs: Vec<f64>,
        fragment_labels: Vec<usize>,
        precursor_labels: Option<Vec<i8>>,
    ) -> PyResult<Self> {
        let precursor_labels_tv = match precursor_labels {
            Some(labels) => labels.into_iter().collect(),
            None => tiny_vec![0i8],
        };
        let fragment_labels_tv = fragment_labels.into_iter().collect();

        let target = OwnedTarget::builder()
            .id(id)
            .precursor(precursor_mz, precursor_charge)
            .maybe_mobility_ook0(mobility)
            .rt_value(rt_seconds)
            .fragment_mzs(fragment_mzs)
            .fragment_labels(fragment_labels_tv)
            .precursor_labels(precursor_labels_tv)
            .try_build()
            .map_err(|e| PyErr::new::<pyo3::exceptions::PyValueError, _>(format!("{:?}", e)))?;

        Ok(Self { inner: target })
    }

    #[getter]
    fn id<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        crate::source_id_to_py(py, &self.inner.id().to_owned_id())
    }

    #[getter]
    fn precursor_mz(&self) -> f64 {
        self.inner.precursor_mz()
    }

    #[getter]
    fn precursor_charge(&self) -> u8 {
        self.inner.precursor_charge()
    }

    #[getter]
    fn rt_seconds(&self) -> Option<f32> {
        self.inner
            .rt()
            .filter(|rt| *rt.axis == timsquery::RtAxis::Seconds)
            .map(|rt| rt.value.0)
    }

    #[getter]
    fn library_rt(&self) -> Option<f32> {
        self.inner.rt().map(|rt| rt.value.0)
    }

    #[getter]
    fn rt_axis(&self) -> &'static str {
        match self.inner.rt().map(|rt| rt.axis) {
            None => "absent",
            Some(timsquery::RtAxis::Seconds) => "seconds",
            Some(timsquery::RtAxis::NormalizedIndex { .. }) => "normalized_index",
            _ => "unspecified",
        }
    }

    #[getter]
    fn mobility(&self) -> Option<f32> {
        self.inner.mobility_ook0()
    }

    #[getter]
    fn num_fragments(&self) -> usize {
        self.inner.fragment_count()
    }

    #[getter]
    fn num_precursors(&self) -> usize {
        self.inner.precursor_count()
    }

    fn __repr__(&self) -> String {
        format!(
            "Target(id={}, mz={:.4}, charge={}, rt={:?} ({}), mob={:?}, frags={}, precs={})",
            self.inner.id(),
            self.inner.precursor_mz(),
            self.inner.precursor_charge(),
            self.library_rt(),
            self.rt_axis(),
            self.inner.mobility_ook0(),
            self.inner.fragment_count(),
            self.inner.precursor_count(),
        )
    }
}
