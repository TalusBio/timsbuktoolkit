//! What a peptide gets when every scan around its apex is explained by all
//! its candidate peptides together.

use timsseek_macros::ScoreBlock;

#[derive(Debug, Clone, Copy, ScoreBlock)]
pub struct ScanFitScores {
    /// Fitted signal of the peptide over all fitted signal in its scans.
    #[feat(raw, optional)]
    pub scan_fit_share: f32,
    /// The same in the apex cycle.
    #[feat(raw, optional)]
    pub scan_fit_share_apex: f32,
    /// Cosine of the prediction with what the other peptides leave.
    #[feat(raw, optional)]
    pub scan_fit_cosine: f32,
    /// Squared error added without the peptide, over its squared intensities.
    #[feat(raw, optional)]
    pub scan_fit_needed: f32,
    /// Scans with a positive coefficient over scans it was fitted in.
    #[feat(raw, optional)]
    pub scan_fit_kept: f32,
    /// Scans it was fitted in.
    #[feat(raw, optional)]
    pub scan_fit_scans: f32,
    /// Correlation of its coefficients with its MS1 signal.
    #[feat(raw, optional)]
    pub scan_fit_ms1_corr: f32,
    /// Cycles from the chosen apex to the largest coefficient.
    #[feat(raw, optional)]
    pub scan_fit_apex_shift: f32,
    /// Share of its matched intensity that another fitted peptide predicts.
    #[feat(raw, optional)]
    pub scan_fit_shared: f32,
    /// Mean number of peptides with a positive coefficient in its scans.
    #[feat(raw, optional)]
    pub scan_fit_crowd: f32,
    /// Share of the intensity in its scans that no peptide explains.
    #[feat(raw, optional)]
    pub scan_fit_unexplained: f32,
}

/// Not fitted in any scan.
impl Default for ScanFitScores {
    fn default() -> Self {
        Self {
            scan_fit_share: f32::NAN,
            scan_fit_share_apex: f32::NAN,
            scan_fit_cosine: f32::NAN,
            scan_fit_needed: f32::NAN,
            scan_fit_kept: f32::NAN,
            scan_fit_scans: f32::NAN,
            scan_fit_ms1_corr: f32::NAN,
            scan_fit_apex_shift: f32::NAN,
            scan_fit_shared: f32::NAN,
            scan_fit_crowd: f32::NAN,
            scan_fit_unexplained: f32::NAN,
        }
    }
}
