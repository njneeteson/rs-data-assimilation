//! [`CellFaceList`] — the internal faces of every cell, in compressed
//! (CSR) form and ascending face order.
//!
//! Matrix–vector products and face-to-cell sums are naturally written as
//! loops over faces that add to both adjacent cells. That cannot run in
//! parallel without races, so the parallel kernels loop over cells instead
//! and gather from each cell's faces. Ascending face order makes the
//! gather add the same terms in the same order as the serial face loop.

/// Internal faces per cell.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CellFaceList {
    start: Vec<usize>,
    faces: Vec<usize>,
}

impl CellFaceList {
    /// From the lower (owner) and upper (neighbour) cell of every internal
    /// face.
    pub fn new(n_cells: usize, lower: &[usize], upper: &[usize]) -> Self {
        let mut start = vec![0usize; n_cells + 1];
        for (&l, &u) in lower.iter().zip(upper) {
            start[l + 1] += 1;
            start[u + 1] += 1;
        }
        for c in 0..n_cells {
            start[c + 1] += start[c];
        }
        let mut next = start.clone();
        let mut faces = vec![0usize; start[n_cells]];
        // Faces are visited in ascending order, so each cell's list is sorted.
        for (f, (&l, &u)) in lower.iter().zip(upper).enumerate() {
            faces[next[l]] = f;
            next[l] += 1;
            faces[next[u]] = f;
            next[u] += 1;
        }
        Self { start, faces }
    }

    /// The internal faces of cell `c`, ascending.
    pub fn of(&self, c: usize) -> &[usize] {
        &self.faces[self.start[c]..self.start[c + 1]]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lists_faces_per_cell_in_order() {
        // Chain 0-1-2-3 plus a face 0-2.
        let l = CellFaceList::new(4, &[0, 0, 1, 2], &[1, 2, 2, 3]);
        assert_eq!(l.of(0), &[0, 1]);
        assert_eq!(l.of(2), &[1, 2, 3]);
        assert_eq!(l.of(3), &[3]);
    }
}
