//! Heap bytes owned by a value, for per-phase memory logs.
//!
//! Always compiled, unlike the tracking allocator: it reads capacities, not
//! allocator state. Each owning crate implements it next to its types, so
//! private fields stay private.

/// Bytes a value owns on the heap, excluding its own inline size.
///
/// Counts capacity, not length: a half-filled `Vec` holds its whole buffer.
/// An estimate where an inner type is foreign; each impl says what it skips.
pub trait HeapSize {
    fn heap_bytes(&self) -> usize;
}

/// Heap bytes of a vec whose elements own no heap memory themselves.
///
/// `Copy` rules out elements that own heap, so this never undercounts. It
/// needs no element walk, unlike the `Vec<T: HeapSize>` impl.
///
/// ```
/// let v: Vec<u32> = Vec::with_capacity(10);
/// assert_eq!(alloc_track::flat_vec_bytes(&v), 40);
/// ```
#[allow(clippy::ptr_arg)] // Capacity, not length: a slice would not do.
pub fn flat_vec_bytes<T: Copy>(v: &Vec<T>) -> usize {
    v.capacity() * size_of::<T>()
}

/// The buffer plus whatever each element owns. Walks every element, so use
/// [`flat_vec_bytes`] for vecs of plain values.
impl<T: HeapSize> HeapSize for Vec<T> {
    fn heap_bytes(&self) -> usize {
        let elements: usize = self.iter().map(HeapSize::heap_bytes).sum();
        self.capacity() * size_of::<T>() + elements
    }
}

impl<T: HeapSize> HeapSize for Option<T> {
    fn heap_bytes(&self) -> usize {
        self.as_ref().map_or(0, HeapSize::heap_bytes)
    }
}

impl HeapSize for String {
    fn heap_bytes(&self) -> usize {
        self.capacity()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_vec_counts_capacity_times_element_size() {
        let mut v: Vec<u64> = Vec::with_capacity(16);
        v.push(1);
        assert_eq!(flat_vec_bytes(&v), v.capacity() * 8);
        assert!(v.capacity() >= 16);
    }

    #[test]
    fn a_vec_of_strings_adds_each_string_buffer() {
        let mut v: Vec<String> = Vec::with_capacity(4);
        v.push(String::with_capacity(100));
        v.push(String::new());
        let expected = v.capacity() * size_of::<String>() + v[0].capacity();
        assert_eq!(v.heap_bytes(), expected);
        assert_eq!(None::<String>.heap_bytes(), 0);
    }
}
