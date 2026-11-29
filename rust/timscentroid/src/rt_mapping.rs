//! The main purpose of this module is to provide some ... domain-knowledge
//! to map indices to retention times. (In essence make more idiomatic the conversion
//! between RT in milliseconds and index in the timsTOF data ... and to distinguish
//! between MS1 and MS2 RTs).
//!
//! I am aware that this seems like a single use bad abstraction but
//! on the longer term It will help with more complex RT mapping needs
//! (eg: schemas where MS1 and MS2 RTs are not aligned 1:1).

use serde::{
    Deserialize,
    Serialize,
};
use std::fmt::Debug;
use std::ops::{
    Range,
    RangeInclusive,
};

/// Most cycles one run can hold. Peaks store their cycle index as a `u16`, so
/// a run with more cycles must be refused at build time, never wrapped.
pub const MAX_CYCLE_COUNT: usize = 1 << 16;

const _: () = assert!(MAX_CYCLE_COUNT - 1 == u16::MAX as usize);

/// Represents an index into the MS1 cycles.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct MS1CycleIndex {
    index: u16,
}

/// Represents an index into the MS2 windows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct WindowCycleIndex {
    index: u16,
}

impl From<MS1CycleIndex> for WindowCycleIndex {
    fn from(cycle: MS1CycleIndex) -> Self {
        Self { index: cycle.index }
    }
}

pub trait RTIndex:
    Copy + PartialEq + Eq + PartialOrd + Ord + std::fmt::Debug + Send + Sync + Debug
{
    fn index(&self) -> usize;
    /// `None` when `index` does not fit the per-peak cycle storage (see
    /// [`MAX_CYCLE_COUNT`]). Use this on values read from outside the process.
    fn try_new(index: u32) -> Option<Self>;
    fn as_u32(&self) -> u32;

    /// # Panics
    /// If `index` is at or above [`MAX_CYCLE_COUNT`]. Index builders refuse runs
    /// with more cycles before any index is created, so this is a programmer
    /// error.
    fn new(index: u32) -> Self {
        Self::try_new(index).unwrap_or_else(|| {
            panic!("cycle index {index} exceeds the {MAX_CYCLE_COUNT}-cycle limit")
        })
    }
}

impl RTIndex for MS1CycleIndex {
    fn index(&self) -> usize {
        usize::from(self.index)
    }

    fn try_new(index: u32) -> Option<Self> {
        u16::try_from(index)
            .ok()
            .map(|index| MS1CycleIndex { index })
    }

    fn as_u32(&self) -> u32 {
        u32::from(self.index)
    }
}

impl RTIndex for WindowCycleIndex {
    fn index(&self) -> usize {
        usize::from(self.index)
    }

    fn try_new(index: u32) -> Option<Self> {
        u16::try_from(index)
            .ok()
            .map(|index| WindowCycleIndex { index })
    }

    fn as_u32(&self) -> u32 {
        u32::from(self.index)
    }
}

#[derive(Clone)]
pub struct CycleToRTMapping<T: RTIndex> {
    // Q: Do I want to newtype the u32 to make clear its meant
    // for RT in milliseconds?
    rt_milis: Vec<u32>,
    phantom: std::marker::PhantomData<T>,
}

fn glimpse_slc_u32(slice: &[u32]) -> String {
    if slice.len() <= 5 {
        format!("{:?}", slice)
    } else {
        format!(
            "[{}, {}, ..., {}, {}] (len={})",
            slice[0],
            slice[1],
            slice[slice.len() - 2],
            slice[slice.len() - 1],
            slice.len()
        )
    }
}

impl<T: RTIndex> Debug for CycleToRTMapping<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("CycleToRTMapping<RTIndex>")
            .field("rt_milis", &glimpse_slc_u32(&self.rt_milis))
            .finish()
    }
}

impl<T: RTIndex> CycleToRTMapping<T> {
    /// # Panics
    /// If `rt_milis` holds more than [`MAX_CYCLE_COUNT`] cycles; builders and
    /// the deserializer refuse such runs first.
    pub fn new(rt_milis: Vec<u32>) -> Self {
        // TODO: check that rt_milis is sorted ascendingly?
        assert!(
            rt_milis.len() <= MAX_CYCLE_COUNT,
            "{} cycles exceed the {MAX_CYCLE_COUNT}-cycle limit",
            rt_milis.len()
        );
        Self {
            rt_milis,
            phantom: std::marker::PhantomData,
        }
    }

    pub fn ms_to_closest_index(&self, rt_milis: u32) -> T {
        // Binary search for the closest RT in milliseconds
        let pos = self.rt_milis.partition_point(|x| *x <= rt_milis);
        if pos == 0 {
            T::new(0)
        } else if pos >= self.rt_milis.len() {
            T::new((self.rt_milis.len() - 1) as u32)
        } else {
            let before = self.rt_milis[pos - 1];
            let after = self.rt_milis[pos];
            if rt_milis - before <= after - rt_milis {
                T::new((pos - 1) as u32)
            } else {
                T::new(pos as u32)
            }
        }
    }

    pub fn range_milis(&self) -> (u32, u32) {
        (
            *self.rt_milis.first().unwrap(),
            *self.rt_milis.last().unwrap(),
        )
    }

    pub fn len(&self) -> usize {
        self.rt_milis.len()
    }

    pub fn unpack(self) -> Vec<u32> {
        self.rt_milis
    }

    pub fn rt_milis_for_index(&self, index: &T) -> Result<u32, RTMappingError> {
        self.rt_milis
            .get(index.index())
            .copied()
            .ok_or(RTMappingError::IndexOutOfBounds)
    }

    pub fn get_slice(&self, range: Range<T>) -> Result<&[u32], RTMappingError> {
        let start = range.start.index();
        let end = range.end.index();
        if start >= self.len() || end > self.len() || start > end {
            return Err(RTMappingError::IndexOutOfBounds);
        }
        Ok(&self.rt_milis[start..end])
    }

    pub fn get_inclusive_slice(&self, range: RangeInclusive<T>) -> Result<&[u32], RTMappingError> {
        let start = range.start().index();
        let end = range.end().index();
        if start >= self.len() || end >= self.len() || start > end {
            return Err(RTMappingError::IndexOutOfBounds);
        }
        Ok(&self.rt_milis[start..=end])
    }
}

/// Fill gaps between acquired frames by interpolating their RTs. Keep the
/// leading baseline at zero and extend the last RT over any trailing gaps.
pub(crate) fn fill_missing_cycle_rts(rts: &mut [u32], frame_present: &[bool]) {
    assert_eq!(rts.len(), frame_present.len());
    let mut gap_start = 0;
    if frame_present.first() == Some(&false) {
        rts[0] = 0;
        gap_start = 1;
    }
    let mut previous_rt = 0;
    for (end, _) in frame_present
        .iter()
        .enumerate()
        .filter(|&(_, present)| *present)
    {
        let end_rt = rts[end];
        let gap = &mut rts[gap_start..end];
        let steps = u32::try_from(gap.len() + 1).expect("cycle count fits u32");
        let delta = u64::from(end_rt - previous_rt);
        for (rt, step) in gap.iter_mut().zip(1..steps) {
            let offset = delta * u64::from(step) / u64::from(steps);
            *rt = previous_rt + u32::try_from(offset).expect("bounded by the RT delta");
        }
        previous_rt = end_rt;
        gap_start = end + 1;
    }
    rts[gap_start..].fill(previous_rt);
    assert!(rts.is_sorted());
}

#[derive(Debug)]
pub enum RTMappingError {
    IndexOutOfBounds,
}

fn cycle_index_overflow<E: serde::de::Error>(index: u32) -> E {
    E::custom(format!(
        "cycle index {index} exceeds the {MAX_CYCLE_COUNT}-cycle limit of the index layout"
    ))
}

impl Serialize for MS1CycleIndex {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_u32(self.as_u32())
    }
}

impl<'de> Deserialize<'de> for MS1CycleIndex {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let index = u32::deserialize(deserializer)?;
        MS1CycleIndex::try_new(index).ok_or_else(|| cycle_index_overflow::<D::Error>(index))
    }
}

impl Serialize for WindowCycleIndex {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        serializer.serialize_u32(self.as_u32())
    }
}

impl<'de> Deserialize<'de> for WindowCycleIndex {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let index = u32::deserialize(deserializer)?;
        WindowCycleIndex::try_new(index).ok_or_else(|| cycle_index_overflow::<D::Error>(index))
    }
}

impl<T: RTIndex> Serialize for CycleToRTMapping<T> {
    fn serialize<S>(&self, serializer: S) -> Result<S::Ok, S::Error>
    where
        S: serde::Serializer,
    {
        self.rt_milis.serialize(serializer)
    }
}

impl<'de, T: RTIndex> Deserialize<'de> for CycleToRTMapping<T> {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: serde::Deserializer<'de>,
    {
        let rt_milis = Vec::<u32>::deserialize(deserializer)?;
        if rt_milis.len() > MAX_CYCLE_COUNT {
            return Err(serde::de::Error::custom(format!(
                "{} cycles exceed the {MAX_CYCLE_COUNT}-cycle limit of the index layout",
                rt_milis.len()
            )));
        }
        Ok(CycleToRTMapping::new(rt_milis))
    }
}

impl<T: RTIndex> alloc_track::HeapSize for CycleToRTMapping<T> {
    fn heap_bytes(&self) -> usize {
        let Self {
            rt_milis,
            phantom: _,
        } = self;
        alloc_track::flat_vec_bytes(rt_milis)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn heap_bytes_counts_the_rt_buffer_capacity() {
        use alloc_track::HeapSize;
        let mut rt_milis = Vec::with_capacity(100);
        rt_milis.extend([10, 20, 30]);
        let capacity = rt_milis.capacity();
        let mapping = CycleToRTMapping::<MS1CycleIndex>::new(rt_milis);
        assert_eq!(mapping.heap_bytes(), capacity * size_of::<u32>());
        assert!(capacity >= 100);
    }

    #[test]
    fn test_ms1_cycle_index_serialization() {
        let index = MS1CycleIndex::new(42);
        let serialized = serde_json::to_string(&index).unwrap();
        assert_eq!(serialized, "42");
        let deserialized: MS1CycleIndex = serde_json::from_str(&serialized).unwrap();
        assert_eq!(deserialized.as_u32(), 42);
    }

    #[test]
    fn test_window_cycle_index_serialization() {
        let index = WindowCycleIndex::new(99);
        let serialized = serde_json::to_string(&index).unwrap();
        assert_eq!(serialized, "99");
        let deserialized: WindowCycleIndex = serde_json::from_str(&serialized).unwrap();
        assert_eq!(deserialized.as_u32(), 99);
    }

    #[test]
    fn missing_cycle_rts_fill_leading_interior_and_trailing_gaps() {
        // Missing slots hold garbage; only acquired cycles carry real RTs.
        let present = [false, false, true, false, false, false, true, false, false];
        let mut rts = [9, 9, 300, 9, 9, 9, 700, 9, 9];
        fill_missing_cycle_rts(&mut rts, &present);
        // Leading: ramp up from a zero baseline. Interior: linear in steps of
        // 400/4. Trailing: hold the last acquired RT.
        assert_eq!(rts, [0, 150, 300, 400, 500, 600, 700, 700, 700]);

        let mut rts = [100, 200, 300];
        fill_missing_cycle_rts(&mut rts, &[true; 3]);
        assert_eq!(rts, [100, 200, 300]);

        let mut rts = [9, 9];
        fill_missing_cycle_rts(&mut rts, &[false; 2]);
        assert_eq!(rts, [0, 0]);
    }

    #[test]
    fn test_container_serde() {
        let mapping: CycleToRTMapping<MS1CycleIndex> =
            CycleToRTMapping::new(vec![1000, 2000, 3000]);
        let serialized = serde_json::to_string(&mapping).unwrap();
        assert_eq!(serialized, r#"[1000,2000,3000]"#);
        let deserialized: CycleToRTMapping<MS1CycleIndex> =
            serde_json::from_str(&serialized).unwrap();
        assert_eq!(deserialized.rt_milis, vec![1000, 2000, 3000]);
    }
}
