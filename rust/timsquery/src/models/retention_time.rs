//! Library coordinates and observed extraction times are different domains.
pub use rt_calibration::RtAxis;

#[derive(Debug, Clone, Copy)]
pub struct RtCoordinate<'a> {
    pub value: rt_calibration::LibraryRT<f32>,
    pub axis: &'a RtAxis,
}

impl RtCoordinate<'static> {
    pub fn seconds(value: f32) -> Self {
        Self {
            value: rt_calibration::LibraryRT(value),
            axis: &RtAxis::Seconds,
        }
    }
}
