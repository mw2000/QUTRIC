#![doc = include_str!("../README.md")]

mod decoder;
pub use decoder::{Forest, Growth, UnionFindDecoder};

mod disjoint_set;
pub use disjoint_set::DisjointSet;

mod error;
pub use error::{BatchError, DecodeError, Input, LogicalsError};

mod logical;
pub use logical::LogicalDecoder;

mod metrics;
pub use metrics::DecodeMetrics;

mod shape;
pub use shape::ShotShape;

mod toric;
pub use toric::ToricDecoder;

mod workspace;
pub use workspace::{Capacity, Workspace};
