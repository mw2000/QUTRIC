//! The star sector of the toric code as a periodic square lattice, stacked in time.

use crate::error::BaselineError;

/// Largest accepted distance. Coordinates and node IDs then fit comfortably in 32 bits.
pub const DISTANCE_MAX: usize = 256;
/// Largest accepted number of detector layers.
pub const LAYERS_MAX: usize = 257;
/// Largest accepted qudit dimension. Charges are bytes, and two of them must add without overflow.
pub const DIMENSION_MAX: usize = 127;

/// A position: layer, row and column.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Site {
    /// Detector layer. Time is not periodic.
    pub layer: i32,
    /// Row, modulo the distance.
    pub row: i32,
    /// Column, modulo the distance.
    pub column: i32,
}

impl Site {
    /// The site a displacement away.
    #[must_use]
    pub fn moved(self, step: Self) -> Self {
        Self {
            layer: self.layer + step.layer,
            row: self.row + step.row,
            column: self.column + step.column,
        }
    }

    /// The opposite displacement.
    #[must_use]
    pub fn reversed(self) -> Self {
        Self { layer: -self.layer, row: -self.row, column: -self.column }
    }
}

/// Sizes and numbering, as `docs/qutrit-conventions.md` defines them.
#[derive(Clone, Copy, Debug)]
pub struct Lattice {
    distance: usize,
    layers: usize,
    dimension: usize,
}

impl Lattice {
    /// # Errors
    ///
    /// Rejects a size outside the limits above.
    pub fn new(distance: usize, layers: usize, dimension: usize) -> Result<Self, BaselineError> {
        let checks = [
            ("distance", distance, 2, DISTANCE_MAX),
            ("layers", layers, 1, LAYERS_MAX),
            ("dimension", dimension, 2, DIMENSION_MAX),
        ];
        for (name, value, min, max) in checks {
            if !(min..=max).contains(&value) {
                return Err(BaselineError::Size { name, value, min, max });
            }
        }
        Ok(Self { distance, layers, dimension })
    }

    /// Rows, and equally columns.
    #[must_use]
    pub fn distance(&self) -> usize {
        self.distance
    }

    /// Detector layers.
    #[must_use]
    pub fn layers(&self) -> usize {
        self.layers
    }

    /// The modulus of the charges: 3 for qutrits.
    #[must_use]
    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// Nodes of the decoding graph.
    #[must_use]
    pub fn node_count(&self) -> usize {
        self.layers * self.distance * self.distance
    }

    /// Edges of the decoding graph: two per node in space, one per node and layer gap in time.
    #[must_use]
    pub fn edge_count(&self) -> usize {
        let cells = self.distance * self.distance;
        2 * self.layers * cells + (self.layers - 1) * cells
    }

    /// Checks a syndrome from outside.
    ///
    /// # Errors
    ///
    /// Rejects a wrong length, a charge out of range, or charges that do not sum to 0.
    pub fn check(&self, syndrome: &[u8]) -> Result<(), BaselineError> {
        let (expected, actual) = (self.node_count(), syndrome.len());
        if actual != expected {
            return Err(BaselineError::SyndromeLength { expected, actual });
        }
        let mut total = 0;
        for (node, &charge) in syndrome.iter().enumerate() {
            let dimension = self.dimension;
            if usize::from(charge) >= dimension {
                return Err(BaselineError::Charge { node, charge, dimension });
            }
            total += usize::from(charge);
        }
        match u8::try_from(total % self.dimension).expect("the dimension fits a byte") {
            0 => Ok(()),
            total => Err(BaselineError::NotNeutral { total }),
        }
    }

    /// Adds two charges.
    #[must_use]
    pub fn add(&self, first: u8, second: u8) -> u8 {
        let sum = usize::from(first) + usize::from(second);
        u8::try_from(sum % self.dimension).expect("the dimension fits a byte")
    }

    /// The charge that annihilates `charge`.
    #[must_use]
    pub fn negate(&self, charge: u8) -> u8 {
        let negated = (self.dimension - usize::from(charge)) % self.dimension;
        u8::try_from(negated).expect("the dimension fits a byte")
    }

    /// The position of a node.
    #[must_use]
    pub fn site(&self, node: usize) -> Site {
        debug_assert!(node < self.node_count());
        let small = |value: usize| i32::try_from(value).expect("coordinates are small");
        let (cells, within) = (self.distance * self.distance, node);
        Site {
            layer: small(node / cells),
            row: small(within % cells / self.distance),
            column: small(within % self.distance),
        }
    }

    /// The node at a position. Rows and columns wrap; the result is `None` outside the layers.
    #[must_use]
    pub fn node(&self, site: Site) -> Option<usize> {
        let layer = usize::try_from(site.layer).ok().filter(|&layer| layer < self.layers)?;
        Some((layer * self.distance + self.wrap(site.row)) * self.distance + self.wrap(site.column))
    }

    /// The shortest displacement between two sites. A tie at half the lattice goes forward.
    #[must_use]
    pub fn displacement(&self, from: Site, to: Site) -> Site {
        Site {
            layer: to.layer - from.layer,
            row: self.shortest(to.row - from.row),
            column: self.shortest(to.column - from.column),
        }
    }

    /// Moves `charge` by `step`, through time, then rows, then columns, and returns where it ends.
    ///
    /// A step may wind around the lattice, which decides the logical outcome of the correction.
    pub fn transport(&self, from: Site, step: Site, charge: u8, correction: &mut [u8]) -> Site {
        assert_eq!(correction.len(), self.edge_count());
        let cells = self.distance * self.distance;
        let mut at = from;
        let node = |site| self.node(site).expect("the path stays inside the layers");
        for _ in 0..step.layer.unsigned_abs() {
            let forward = step.layer > 0;
            at.layer -= i32::from(!forward);
            self.push(correction, 2 * self.layers * cells + node(at), forward, charge);
            at.layer += i32::from(forward);
        }
        // A layer holds its horizontal edges first, then its vertical ones.
        let layer = usize::try_from(at.layer).expect("inside the layers");
        for _ in 0..step.row.unsigned_abs() {
            let forward = step.row > 0;
            at.row -= i32::from(!forward);
            self.push(correction, node(at) + (layer + 1) * cells, forward, charge);
            at.row += i32::from(forward);
        }
        for _ in 0..step.column.unsigned_abs() {
            let forward = step.column > 0;
            at.column -= i32::from(!forward);
            self.push(correction, node(at) + layer * cells, forward, charge);
            at.column += i32::from(forward);
        }
        at
    }

    /// Power k on an edge adds k to the charge of its tail and -k to the charge of its head.
    fn push(&self, correction: &mut [u8], edge: usize, forward: bool, charge: u8) {
        let power = if forward { charge } else { self.negate(charge) };
        correction[edge] = self.add(correction[edge], power);
    }

    fn signed_distance(&self) -> i32 {
        i32::try_from(self.distance).expect("the distance is small")
    }

    fn wrap(&self, coordinate: i32) -> usize {
        let wrapped = coordinate.rem_euclid(self.signed_distance());
        usize::try_from(wrapped).expect("a remainder is not negative")
    }

    fn shortest(&self, difference: i32) -> i32 {
        let distance = self.signed_distance();
        let forward = difference.rem_euclid(distance);
        if 2 * forward > distance { forward - distance } else { forward }
    }
}
