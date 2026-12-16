use calibrt::{
    CalibRtError,
    CalibrationState,
    LibraryRT,
    ObservedRTSeconds,
};

#[test]
fn one_crowded_apex_cannot_hide_the_late_gradient() {
    // Four observations per diagonal cell. One cycle wins every later
    // column, with its strongest cell at the far end of the library.
    let ridge = (0..20)
        .flat_map(|i| (0..4).map(move |j| (i as f64 + 0.5, i as f64 + 0.2 + 0.2 * j as f64)));
    let stripe = (10..20).flat_map(|i| std::iter::repeat_n((i as f64 + 0.5, 9.5), i));
    let mut state = CalibrationState::deferred(20, 30).unwrap();
    state.refit(20, ridge.chain(stripe)).unwrap();
    let late = state.curve().unwrap().predict(LibraryRT(18.5)).unwrap();
    assert!((late.0 - 18.5).abs() < 0.5, "got {late:?}");
    let snapshot = state.snapshot();
    let fit = state.saved_fit().unwrap();
    assert!(snapshot.points.iter().all(|p| p[2] == 1.0));
    let total = state
        .grid_cells()
        .iter()
        .map(|n| n.center.weight)
        .sum::<f64>();
    let budget = 2.0 * snapshot.points.len() as f64 / 81.0;
    assert!((total - 80.0 - budget).abs() < 1e-8);
    state.fit();
    assert_eq!(state.saved_fit().unwrap(), fit);
    assert_eq!(
        CalibrationState::from_snapshot(&snapshot)
            .unwrap()
            .saved_fit()
            .unwrap(),
        fit
    );

    // Appending a cycle after a capped fit must not retain the old budget.
    state
        .update(std::iter::once((
            LibraryRT(14.5),
            ObservedRTSeconds(14.5),
            1.0,
        )))
        .unwrap();
    state.fit();
    let fresh = CalibrationState::from_snapshot(&state.snapshot()).unwrap();
    assert_eq!(state.saved_fit(), fresh.saved_fit());
}

#[test]
fn a_retry_without_better_coverage_restores_the_original_grid() {
    // A falling line admits no increasing path even with a cycle cap.
    let mut state = CalibrationState::deferred(10, 30).unwrap();
    let line = (0..10).map(|i| (i as f64, 9.0 - i as f64));
    state
        .refit(10, line.chain(std::iter::repeat_n((5.0, 4.0), 30)))
        .unwrap();
    assert!(state.curve().is_none());
    let strongest = state
        .grid_cells()
        .iter()
        .map(|n| n.center.weight)
        .fold(0.0, f64::max);
    assert_eq!(strongest, 31.0);
    let snapshot = state.snapshot();
    state.reset();
    assert!(state.fit_points().is_empty());
    assert_eq!(snapshot.points.len(), 40);
}

#[test]
fn full_span_diagonal_keeps_its_original_votes() {
    let mut state = CalibrationState::deferred(20, 30).unwrap();
    let ridge = (0..20).map(|i| (i as f64, i as f64));
    state
        .refit(20, ridge.chain(std::iter::repeat_n((10.0, 10.0), 50)))
        .unwrap();
    let path = state.curve().unwrap().points();
    assert_eq!(path.len(), 20);
    assert_eq!(path[10].weight, 51.0);
}

/// A degenerate range on *either* axis is an error. Both, because the two are
/// separate checks in `grid::spans` -- dropping the y one leaves the x case
/// green.
#[test]
fn a_zero_range_on_either_axis_is_rejected() {
    for (x_range, y_range) in [((50.0, 50.0), (0.0, 100.0)), ((0.0, 100.0), (60.0, 60.0))] {
        let result = CalibrationState::new(50, x_range, y_range, 30);
        assert!(
            matches!(result, Err(CalibRtError::ZeroRange)),
            "x {x_range:?} y {y_range:?} must be rejected"
        );
    }
}

#[test]
fn predicting_outside_the_calibrated_range_is_out_of_bounds() {
    let mut state = CalibrationState::deferred(30, 30).unwrap();
    state
        .refit(30, (0..50).map(|i| (i as f64, i as f64)))
        .unwrap();

    let curve = state.curve().expect("the diagonal must fit");
    assert!((curve.predict(LibraryRT(25.0)).unwrap().0 - 25.0).abs() < 5.0);
    assert!(matches!(
        curve.predict(LibraryRT(100.0)),
        Err(CalibRtError::OutOfBounds(_))
    ));
}
