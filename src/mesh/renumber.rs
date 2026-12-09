//! Reverse Cuthill–McKee (RCM) cell renumbering.
//!
//! The order of cells decides the sparsity pattern ("bandwidth") of every
//! matrix the solver builds. Mesh generators produce cells in a fairly
//! random order; RCM reorders them so that neighbouring cells get nearby
//! numbers. That makes the incomplete-factorisation preconditioners far more
//! effective and improves memory locality. Renumbering is done once, when
//! the mesh is created or imported, so the on-disk cell order is already
//! the solver's order.

use super::poly_mesh::{PolyMesh2d, edge_key};
use std::collections::{HashMap, VecDeque};

/// Cell-to-cell adjacency through shared edges.
pub fn cell_adjacency(mesh: &PolyMesh2d) -> Vec<Vec<usize>> {
    let mut edge_cells: HashMap<(usize, usize), Vec<usize>> = HashMap::new();
    for (c, cell) in mesh.cells.iter().enumerate() {
        for i in 0..cell.len() {
            edge_cells.entry(edge_key(cell[i], cell[(i + 1) % cell.len()])).or_default().push(c);
        }
    }
    let mut adj = vec![Vec::new(); mesh.n_cells()];
    for cells in edge_cells.values() {
        if let [a, b] = cells[..] {
            adj[a].push(b);
            adj[b].push(a);
        }
    }
    // The hash map visits edges in an arbitrary order that changes from run
    // to run; sorted lists make the renumbering (and so the mesh files)
    // reproducible.
    for nbs in &mut adj {
        nbs.sort_unstable();
    }
    adj
}

/// The RCM order: `order[new] = old`.
pub fn reverse_cuthill_mckee(adj: &[Vec<usize>]) -> Vec<usize> {
    let n = adj.len();
    let mut visited = vec![false; n];
    let mut order = Vec::with_capacity(n);
    // Process every connected component, each starting from a
    // minimum-degree cell (a cheap approximation of a peripheral cell).
    let mut by_degree: Vec<usize> = (0..n).collect();
    by_degree.sort_by_key(|&c| adj[c].len());
    for &start in &by_degree {
        if visited[start] {
            continue;
        }
        let mut queue = VecDeque::from([start]);
        visited[start] = true;
        while let Some(c) = queue.pop_front() {
            order.push(c);
            let mut next: Vec<usize> = adj[c].iter().copied().filter(|&nb| !visited[nb]).collect();
            next.sort_by_key(|&nb| adj[nb].len());
            for nb in next {
                visited[nb] = true;
                queue.push_back(nb);
            }
        }
    }
    order.reverse();
    order
}

/// Renumber the cells of `mesh` in RCM order.
pub fn renumber_cells(mesh: &mut PolyMesh2d) {
    let order = reverse_cuthill_mckee(&cell_adjacency(mesh));
    mesh.reorder_cells(&order);
}

/// Matrix bandwidth: the largest index difference between neighbours.
pub fn bandwidth(adj: &[Vec<usize>]) -> usize {
    adj.iter()
        .enumerate()
        .flat_map(|(c, nbs)| nbs.iter().map(move |&nb| c.abs_diff(nb)))
        .max()
        .unwrap_or(0)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rcm_is_a_permutation_and_reduces_bandwidth() {
        // A path graph numbered badly: 0-5-1-4-2-3
        let edges = [(0, 5), (5, 1), (1, 4), (4, 2), (2, 3)];
        let mut adj = vec![Vec::new(); 6];
        for (a, b) in edges {
            adj[a].push(b);
            adj[b].push(a);
        }
        let order = reverse_cuthill_mckee(&adj);
        let mut sorted = order.clone();
        sorted.sort();
        assert_eq!(sorted, (0..6).collect::<Vec<_>>());
        // Renumber adjacency.
        let mut new_of_old = [0; 6];
        for (new, &old) in order.iter().enumerate() {
            new_of_old[old] = new;
        }
        let new_adj: Vec<Vec<usize>> = order.iter().map(|&old| adj[old].iter().map(|&o| new_of_old[o]).collect()).collect();
        assert_eq!(bandwidth(&new_adj), 1);
        assert!(bandwidth(&adj) > 1);
    }
}
