//! What the mobility values of a run are.

use serde::{
    Deserialize,
    Serialize,
};

/// The mobility axis of a run. Its peaks carry a mobility only on [`Self::Ook0`].
///
/// The serialized names are those saved indices already have.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MobilityAxis {
    /// The instrument separates no ions by mobility, or the file does not say so.
    Absent,
    /// Inverse reduced mobility, 1/K0, read with every peak.
    Ook0,
    /// The file declares an axis that is not read.
    #[serde(rename = "Unsupported")]
    Unread(UnreadAxis),
}

/// An axis a file declares and its reader leaves out.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum UnreadAxis {
    #[serde(rename = "FAIMS compensation voltage")]
    FaimsVoltage,
    #[serde(rename = "drift time")]
    DriftTime,
    /// 1/K0 in an mzML file.
    #[serde(rename = "1/K0", alias = "1/K0, which is not read from mzML")]
    Ook0,
}

impl MobilityAxis {
    /// Indices saved before the axis was recorded all came from timsTOF runs.
    pub(crate) fn of_older_indices() -> Self {
        Self::Ook0
    }
}

impl std::fmt::Display for MobilityAxis {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Absent => "none",
            Self::Ook0 => "1/K0",
            Self::Unread(UnreadAxis::FaimsVoltage) => "FAIMS compensation voltage, not read",
            Self::Unread(UnreadAxis::DriftTime) => "drift time, not read",
            Self::Unread(UnreadAxis::Ook0) => "1/K0, not read from mzML",
        })
    }
}
