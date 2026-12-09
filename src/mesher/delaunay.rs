//! Constrained Delaunay triangulation (CDT).
//!
//! The triangulation starts as one huge "super triangle" and grows by
//! inserting points one at a time:
//!
//! * **Point insertion** (Bowyer–Watson): find the triangle containing the
//!   point, grow the *cavity* of triangles whose circumcircle contains the
//!   point (never across a constrained edge), delete it and re-fill it with
//!   a fan of triangles around the new point.
//! * **Constraint recovery** (Sloan 1993): a required edge that is missing
//!   is forced in by flipping the edges that cross it.
//! * **Region classification**: triangles are labelled by how many
//!   constrained edges separate them from the super triangle; odd counts are
//!   inside the domain (inside the outer boundary, outside holes).
//!
//! Triangles are stored in an array with vertex and neighbour indices;
//! `nbr[i]` is the triangle across the edge opposite `v[i]`, i.e. across the
//! edge `(v[i+1], v[i+2])`. All triangles are counter-clockwise.

use crate::geometry::Vec2;
use crate::geometry::predicates::{in_circle, orient2d, segments_properly_intersect};
use crate::geometry::rng::SplitMix64;
use anyhow::{Result, bail};
use std::collections::{HashMap, HashSet, VecDeque};

const NONE: usize = usize::MAX;
/// Number of super-triangle vertices (they are points 0, 1, 2).
const N_SUPER: usize = 3;

#[derive(Debug, Clone, Copy)]
pub struct Triangle {
    pub v: [usize; 3],
    pub nbr: [usize; 3],
    pub alive: bool,
}

impl Triangle {
    /// The two vertices of the edge opposite vertex slot `i`.
    fn edge(&self, i: usize) -> (usize, usize) {
        (self.v[(i + 1) % 3], self.v[(i + 2) % 3])
    }

    fn slot_of_vertex(&self, vertex: usize) -> Option<usize> {
        self.v.iter().position(|&x| x == vertex)
    }

    /// Slot whose opposite edge is `{a, b}`.
    fn slot_of_edge(&self, a: usize, b: usize) -> Option<usize> {
        (0..3).find(|&i| {
            let (p, q) = self.edge(i);
            (p == a && q == b) || (p == b && q == a)
        })
    }
}

pub struct Triangulation {
    pub points: Vec<Vec2>,
    pub triangles: Vec<Triangle>,
    constrained: HashSet<(usize, usize)>,
    /// Some live triangle touching each vertex (for edge lookup).
    vertex_triangle: Vec<usize>,
    free_slots: Vec<usize>,
    last_located: usize,
    rng: SplitMix64,
}

fn key(a: usize, b: usize) -> (usize, usize) {
    if a < b { (a, b) } else { (b, a) }
}

impl Triangulation {
    /// An empty triangulation whose super triangle comfortably contains
    /// the box `[lo, hi]`.
    pub fn new(lo: Vec2, hi: Vec2) -> Self {
        let centre = 0.5 * (lo + hi);
        let r = (hi - lo).norm().max(1e-12) * 20.0;
        let points = vec![
            centre + Vec2::new(-r, -r),
            centre + Vec2::new(r, -r),
            centre + Vec2::new(0.0, r),
        ];
        Self {
            points,
            triangles: vec![Triangle { v: [0, 1, 2], nbr: [NONE; 3], alive: true }],
            constrained: HashSet::new(),
            vertex_triangle: vec![0, 0, 0],
            free_slots: Vec::new(),
            last_located: 0,
            rng: SplitMix64::new(0x5EED),
        }
    }

    /// Index offset of user points (the super-triangle points come first).
    pub fn first_user_point() -> usize {
        N_SUPER
    }

    pub fn is_constrained(&self, a: usize, b: usize) -> bool {
        self.constrained.contains(&key(a, b))
    }

    fn pos(&self, t: usize, slot: usize) -> Vec2 {
        self.points[self.triangles[t].v[slot]]
    }

    // ------------------------------------------------------------------
    // Point location
    // ------------------------------------------------------------------

    /// A triangle containing `p` (stochastic visibility walk, with a linear
    /// search as fallback).
    fn locate(&mut self, p: Vec2) -> usize {
        let mut t = self.last_located;
        if !self.triangles[t].alive {
            t = self.triangles.iter().position(|t| t.alive).unwrap();
        }
        let max_steps = 4 * self.triangles.len() + 100;
        'walk: for _ in 0..max_steps {
            let start = self.rng.below(3);
            for k in 0..3 {
                let i = (start + k) % 3;
                let (a, b) = self.triangles[t].edge(i);
                if orient2d(self.points[a], self.points[b], p) < 0.0 {
                    let next = self.triangles[t].nbr[i];
                    if next == NONE {
                        break 'walk;
                    }
                    t = next;
                    continue 'walk;
                }
            }
            self.last_located = t;
            return t;
        }
        // Fallback: exhaustive search.
        let found = (0..self.triangles.len())
            .find(|&t| {
                let tr = &self.triangles[t];
                tr.alive && (0..3).all(|i| orient2d(self.pos(t, (i + 1) % 3), self.pos(t, (i + 2) % 3), p) >= 0.0)
            })
            .expect("point outside the super triangle");
        self.last_located = found;
        found
    }

    // ------------------------------------------------------------------
    // Point insertion (Bowyer-Watson, constrained)
    // ------------------------------------------------------------------

    /// Insert a point and return its index.
    pub fn insert_point(&mut self, p: Vec2) -> usize {
        let id = self.points.len();
        self.points.push(p);
        self.vertex_triangle.push(NONE);
        let seed = self.locate(p);
        let cavity = self.cavity(seed, p);
        self.fill_cavity(&cavity, id);
        id
    }

    /// The set of triangles to remove for inserting `p`: Delaunay-violating
    /// triangles reachable from `seed` without crossing constraints, made
    /// star-shaped with respect to `p`.
    fn cavity(&self, seed: usize, p: Vec2) -> Vec<usize> {
        let mut inside: HashSet<usize> = HashSet::from([seed]);
        let mut stack = vec![seed];
        while let Some(t) = stack.pop() {
            for i in 0..3 {
                let n = self.triangles[t].nbr[i];
                if n == NONE || inside.contains(&n) {
                    continue;
                }
                let (a, b) = self.triangles[t].edge(i);
                if self.is_constrained(a, b) {
                    continue;
                }
                let [x, y, z] = self.triangles[n].v;
                if in_circle(self.points[x], self.points[y], self.points[z], p) > 0.0 {
                    inside.insert(n);
                    stack.push(n);
                }
            }
        }
        // Repair: every boundary edge must be visible from p. Inconsistent
        // floating-point predicates can violate this; drop offenders.
        // Hash-set order changes from run to run: visit the triangles in
        // sorted order so the mesh is reproducible.
        loop {
            let mut offender = None;
            let mut sorted: Vec<usize> = inside.iter().copied().collect();
            sorted.sort_unstable();
            'search: for &t in &sorted {
                for i in 0..3 {
                    let n = self.triangles[t].nbr[i];
                    if n != NONE && inside.contains(&n) {
                        continue;
                    }
                    let (a, b) = self.triangles[t].edge(i);
                    if orient2d(self.points[a], self.points[b], p) <= 0.0 && t != seed {
                        offender = Some(t);
                        break 'search;
                    }
                }
            }
            match offender {
                Some(t) => {
                    inside.remove(&t);
                    inside = self.connected_part(&inside, seed);
                }
                None => break,
            }
        }
        let mut cavity: Vec<usize> = inside.into_iter().collect();
        cavity.sort_unstable();
        cavity
    }

    /// The part of `set` connected to `seed` through shared edges.
    fn connected_part(&self, set: &HashSet<usize>, seed: usize) -> HashSet<usize> {
        let mut out = HashSet::from([seed]);
        let mut stack = vec![seed];
        while let Some(t) = stack.pop() {
            for &n in &self.triangles[t].nbr {
                if n != NONE && set.contains(&n) && out.insert(n) {
                    stack.push(n);
                }
            }
        }
        out
    }

    fn new_triangle(&mut self, tri: Triangle) -> usize {
        if let Some(slot) = self.free_slots.pop() {
            self.triangles[slot] = tri;
            slot
        } else {
            self.triangles.push(tri);
            self.triangles.len() - 1
        }
    }

    /// Replace the cavity by a fan of triangles around point `id`.
    fn fill_cavity(&mut self, cavity: &[usize], id: usize) {
        let in_cavity: HashSet<usize> = cavity.iter().copied().collect();
        // Boundary edges (a, b) of the cavity, counter-clockwise, with the
        // triangle outside each one.
        let mut boundary = Vec::new();
        for &t in cavity {
            for i in 0..3 {
                let n = self.triangles[t].nbr[i];
                if n == NONE || !in_cavity.contains(&n) {
                    let (a, b) = self.triangles[t].edge(i);
                    boundary.push((a, b, n));
                }
            }
        }
        for &t in cavity {
            self.triangles[t].alive = false;
            self.free_slots.push(t);
        }
        // New triangle (a, b, id): slot 2 (opposite id) faces outward.
        let mut by_start: HashMap<usize, usize> = HashMap::with_capacity(boundary.len());
        let mut created = Vec::with_capacity(boundary.len());
        for &(a, b, outside) in &boundary {
            let t = self.new_triangle(Triangle { v: [a, b, id], nbr: [NONE, NONE, outside], alive: true });
            if outside != NONE {
                let slot = self.triangles[outside].slot_of_edge(a, b).expect("cavity neighbour lost its edge");
                self.triangles[outside].nbr[slot] = t;
            }
            by_start.insert(a, t);
            created.push(t);
            self.vertex_triangle[a] = t;
            self.vertex_triangle[b] = t;
        }
        // Link the fan: triangle (a, b, id) shares edge (b, id) with the
        // triangle starting at b.
        for &t in &created {
            let b = self.triangles[t].v[1];
            let next = by_start[&b];
            self.triangles[t].nbr[0] = next; // opposite a: edge (b, id)
            self.triangles[next].nbr[1] = t; // opposite b': edge (id, a')
        }
        self.vertex_triangle[id] = created[0];
        self.last_located = created[0];
    }

    // ------------------------------------------------------------------
    // Edges, flips and constraints
    // ------------------------------------------------------------------

    /// Find a live triangle containing edge (u, v): returns (triangle, slot
    /// opposite the edge).
    fn find_edge(&self, u: usize, v: usize) -> Option<(usize, usize)> {
        let start = self.vertex_triangle[u];
        if start != NONE && self.triangles[start].alive && self.triangles[start].slot_of_vertex(u).is_some() {
            // Walk around u in both directions.
            for dir in [1usize, 2] {
                let mut t = start;
                for _ in 0..self.triangles.len() {
                    if let Some(slot) = self.triangles[t].slot_of_edge(u, v) {
                        return Some((t, slot));
                    }
                    let j = self.triangles[t].slot_of_vertex(u).unwrap();
                    let next = self.triangles[t].nbr[(j + dir) % 3];
                    if next == NONE || next == start {
                        break;
                    }
                    t = next;
                }
            }
        }
        // Fallback: scan.
        (0..self.triangles.len())
            .filter(|&t| self.triangles[t].alive)
            .find_map(|t| self.triangles[t].slot_of_edge(u, v).map(|s| (t, s)))
    }

    /// Flip the edge opposite `slot` of triangle `t1`. Returns the two
    /// triangles (which keep their indices).
    fn flip(&mut self, t1: usize, slot1: usize) -> (usize, usize) {
        let tri1 = self.triangles[t1];
        let t2 = tri1.nbr[slot1];
        let a = tri1.v[slot1];
        let (b, c) = tri1.edge(slot1);
        let tri2 = self.triangles[t2];
        let slot2 = tri2.slot_of_edge(b, c).unwrap();
        let d = tri2.v[slot2];
        // t1 = (a, b, c), t2 = (d, c, b).
        let n_ca = tri1.nbr[(slot1 + 1) % 3]; // opposite b
        let n_ab = tri1.nbr[(slot1 + 2) % 3]; // opposite c
        let n_bd = tri2.nbr[(slot2 + 1) % 3]; // opposite c in t2 = (d, c, b)
        let n_dc = tri2.nbr[(slot2 + 2) % 3]; // opposite b in t2
        self.triangles[t1] = Triangle { v: [a, b, d], nbr: [n_bd, t2, n_ab], alive: true };
        self.triangles[t2] = Triangle { v: [a, d, c], nbr: [n_dc, n_ca, t1], alive: true };
        if n_bd != NONE {
            let s = self.triangles[n_bd].slot_of_edge(b, d).unwrap();
            self.triangles[n_bd].nbr[s] = t1;
        }
        if n_ca != NONE {
            let s = self.triangles[n_ca].slot_of_edge(c, a).unwrap();
            self.triangles[n_ca].nbr[s] = t2;
        }
        for (v, t) in [(a, t1), (b, t1), (d, t1), (c, t2)] {
            self.vertex_triangle[v] = t;
        }
        (t1, t2)
    }

    /// Make the edge (a, b) part of the triangulation and mark it as
    /// constrained (Sloan's edge-flipping algorithm).
    pub fn insert_constraint(&mut self, a: usize, b: usize) -> Result<()> {
        if self.find_edge(a, b).is_none() {
            let (pa, pb) = (self.points[a], self.points[b]);
            let mut queue: VecDeque<(usize, usize)> = VecDeque::new();
            let mut seen = HashSet::new();
            for t in 0..self.triangles.len() {
                if !self.triangles[t].alive {
                    continue;
                }
                for i in 0..3 {
                    let (u, v) = self.triangles[t].edge(i);
                    if segments_properly_intersect(pa, pb, self.points[u], self.points[v]) && seen.insert(key(u, v)) {
                        queue.push_back((u, v));
                    }
                }
            }
            if queue.is_empty() {
                bail!("constraint edge ({a}, {b}) passes exactly through another point");
            }
            let mut guard = 0usize;
            while let Some((u, v)) = queue.pop_front() {
                guard += 1;
                if guard > 1_000_000 {
                    bail!("constraint recovery for edge ({a}, {b}) did not converge");
                }
                if self.is_constrained(u, v) {
                    bail!("boundary edges ({a}, {b}) and ({u}, {v}) cross each other");
                }
                let Some((t1, s1)) = self.find_edge(u, v) else { continue };
                let t2 = self.triangles[t1].nbr[s1];
                let p1 = self.triangles[t1].v[s1];
                let s2 = self.triangles[t2].slot_of_edge(u, v).unwrap();
                let p2 = self.triangles[t2].v[s2];
                // Only a strictly convex quadrilateral can be flipped.
                if segments_properly_intersect(self.points[p1], self.points[p2], self.points[u], self.points[v]) {
                    self.flip(t1, s1);
                    if p1 != a && p1 != b && p2 != a && p2 != b
                        && segments_properly_intersect(pa, pb, self.points[p1], self.points[p2])
                    {
                        queue.push_back((p1, p2));
                    }
                } else {
                    queue.push_back((u, v));
                }
            }
        }
        if self.find_edge(a, b).is_none() {
            bail!("could not recover boundary edge ({a}, {b})");
        }
        self.constrained.insert(key(a, b));
        Ok(())
    }

    /// Flip non-constrained edges until every edge is locally Delaunay.
    pub fn restore_delaunay(&mut self) {
        for _sweep in 0..50 {
            let mut flipped = 0;
            for t in 0..self.triangles.len() {
                if !self.triangles[t].alive {
                    continue;
                }
                for i in 0..3 {
                    let n = self.triangles[t].nbr[i];
                    if n == NONE {
                        continue;
                    }
                    let (b, c) = self.triangles[t].edge(i);
                    if self.is_constrained(b, c) {
                        continue;
                    }
                    let a = self.triangles[t].v[i];
                    let d = self.triangles[n].v[self.triangles[n].slot_of_edge(b, c).unwrap()];
                    let (pa, pb, pc, pd) = (self.points[a], self.points[b], self.points[c], self.points[d]);
                    let scale = (pb - pa).norm_sq() * (pc - pa).norm_sq();
                    if in_circle(pa, pb, pc, pd) > 1e-12 * scale
                        && segments_properly_intersect(pa, pd, pb, pc)
                    {
                        self.flip(t, i);
                        flipped += 1;
                        break;
                    }
                }
            }
            if flipped == 0 {
                return;
            }
        }
    }

    // ------------------------------------------------------------------
    // Region classification and output
    // ------------------------------------------------------------------

    /// For every triangle, whether it is inside the domain: reachable from
    /// the super triangle by crossing an odd number of constrained edges.
    pub fn inside_mask(&self) -> Vec<bool> {
        let n = self.triangles.len();
        let mut depth = vec![u32::MAX; n];
        let mut queue = VecDeque::new();
        for (t, tri) in self.triangles.iter().enumerate() {
            if tri.alive && tri.v.iter().any(|&v| v < N_SUPER) {
                depth[t] = 0;
                queue.push_back(t);
            }
        }
        // 0-1 breadth-first search: crossing a constraint costs 1.
        while let Some(t) = queue.pop_front() {
            for i in 0..3 {
                let nb = self.triangles[t].nbr[i];
                if nb == NONE {
                    continue;
                }
                let (a, b) = self.triangles[t].edge(i);
                let cost = u32::from(self.is_constrained(a, b));
                let d = depth[t] + cost;
                if d < depth[nb] {
                    depth[nb] = d;
                    if cost == 0 {
                        queue.push_front(nb);
                    } else {
                        queue.push_back(nb);
                    }
                }
            }
        }
        (0..n).map(|t| self.triangles[t].alive && depth[t] % 2 == 1 && depth[t] != u32::MAX).collect()
    }

    /// Vertex triples of the triangles inside the domain.
    pub fn inside_triangles(&self) -> Vec<[usize; 3]> {
        let mask = self.inside_mask();
        self.triangles.iter().zip(mask).filter(|(_, m)| *m).map(|(t, _)| t.v).collect()
    }

    /// Live triangles that do not touch the super triangle: the
    /// triangulation of the convex hull of the points (useful when no
    /// constraints were inserted).
    pub fn hull_triangles(&self) -> Vec<[usize; 3]> {
        self.triangles.iter().filter(|t| t.alive && t.v.iter().all(|&v| v >= N_SUPER)).map(|t| t.v).collect()
    }

    /// Neighbouring vertices of every vertex over the given triangles.
    pub fn vertex_neighbours(&self, triangles: &[[usize; 3]]) -> Vec<Vec<usize>> {
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); self.points.len()];
        for t in triangles {
            for i in 0..3 {
                let (a, b) = (t[i], t[(i + 1) % 3]);
                if !adj[a].contains(&b) {
                    adj[a].push(b);
                }
                if !adj[b].contains(&a) {
                    adj[b].push(a);
                }
            }
        }
        adj
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Square with a square hole, constrained, plus interior points.
    #[test]
    fn square_with_hole() {
        let mut tr = Triangulation::new(Vec2::new(0.0, 0.0), Vec2::new(4.0, 4.0));
        let outer = [Vec2::new(0.0, 0.0), Vec2::new(4.0, 0.0), Vec2::new(4.0, 4.0), Vec2::new(0.0, 4.0)];
        let hole = [Vec2::new(1.5, 1.5), Vec2::new(1.5, 2.5), Vec2::new(2.5, 2.5), Vec2::new(2.5, 1.5)];
        let o: Vec<usize> = outer.iter().map(|&p| tr.insert_point(p)).collect();
        let h: Vec<usize> = hole.iter().map(|&p| tr.insert_point(p)).collect();
        for loop_ids in [&o, &h] {
            for i in 0..4 {
                tr.insert_constraint(loop_ids[i], loop_ids[(i + 1) % 4]).unwrap();
            }
        }
        let mut rng = SplitMix64::new(1);
        for _ in 0..200 {
            let p = Vec2::new(rng.uniform(0.05, 3.95), rng.uniform(0.05, 3.95));
            if !(1.4..2.6).contains(&p.x) || !(1.4..2.6).contains(&p.y) {
                tr.insert_point(p);
            }
        }
        tr.restore_delaunay();
        let tris = tr.inside_triangles();
        let area: f64 = tris
            .iter()
            .map(|t| 0.5 * orient2d(tr.points[t[0]], tr.points[t[1]], tr.points[t[2]]))
            .sum();
        assert!((area - 15.0).abs() < 1e-9, "area {area}");
        assert!(tris.iter().all(|t| orient2d(tr.points[t[0]], tr.points[t[1]], tr.points[t[2]]) > 0.0));
    }

    /// A long thin constraint that must be recovered by flips.
    #[test]
    fn recovers_a_crossing_constraint() {
        let mut tr = Triangulation::new(Vec2::new(-1.0, -1.0), Vec2::new(11.0, 1.0));
        let a = tr.insert_point(Vec2::new(0.0, 0.0));
        let b = tr.insert_point(Vec2::new(10.0, 0.0));
        for i in 1..10 {
            tr.insert_point(Vec2::new(i as f64, 0.3 * if i % 2 == 0 { 1.0 } else { -1.0 }));
        }
        tr.insert_constraint(a, b).unwrap();
        assert!(tr.find_edge(a, b).is_some());
    }
}
