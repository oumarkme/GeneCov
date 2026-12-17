// Copyright (C) 2026 Jen-Hsiang Ou
// SPDX-License-Identifier: GPL-3.0-or-later

//! GeneCov core: target regions, BAM and CRAM input, and per-base depth with the rules of
//! `samtools depth` 1.25.

pub mod annotation;
pub mod bed;
pub mod capture;
pub mod depth;
pub mod input;
pub mod qc;
pub mod regions;
pub mod report;
pub mod run;
pub mod stats;
pub mod targets;
