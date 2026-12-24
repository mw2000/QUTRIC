#![doc = include_str!("../README.md")]

mod decoder;
pub use decoder::{Growth, UnionFindDecoder};

mod disjoint_set;
pub use disjoint_set::DisjointSet;

mod error;
pub use error::{BatchError, DecodeError, Input};

mod logical;
pub use logical::{LogicalDecoder, LogicalsError};

mod metrics;
pub use metrics::DecodeMetrics;

mod toric;
pub use toric::ToricDecoder;

mod workspace;
pub use workspace::Workspace;
