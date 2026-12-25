#![doc = include_str!("../README.md")]

mod charge;
pub use charge::{Charge, Parity, Trit};

mod decoder;
pub use decoder::{Forest, GraphDecoder, Growth, QutritUnionFindDecoder, UnionFindDecoder};

mod disjoint_set;
pub use disjoint_set::DisjointSet;

mod error;
pub use error::{BatchError, DecodeError, Input, LogicalsError};

mod logical;
pub use logical::{FlipDecoder, LogicalDecoder, QutritLogicalDecoder};

mod metrics;
pub use metrics::DecodeMetrics;

mod shape;
pub use shape::ShotShape;

mod toric;
pub use toric::{QutritToricDecoder, SectorsDecoder, ToricDecoder};

mod workspace;
pub use workspace::{Capacity, ChargeWorkspace, QutritWorkspace, Workspace};
