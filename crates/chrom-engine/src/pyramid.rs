use serde::{Deserialize, Serialize};

/// One power-of-2 aggregated min-max bucket preserving exact local extrema and x ordering.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MinMaxBucket {
    pub x_start: f64,
    pub x_end: f64,
    pub y_min: f64,
    pub y_max: f64,
    pub x_at_min: f64,
    pub x_at_max: f64,
}

/// Output point emitted by a viewport query for 120 Hz Canvas2D polyline rendering.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ViewportSample {
    pub x: f64,
    pub y: f64,
}

/// Power-of-2 lossless min-max mipmap pyramid enabling O(log N + pixels) viewport queries
/// over 10M+ point chromatographic traces without ever dropping narrow peaks or spikes.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MinMaxPyramid {
    raw_x: Vec<f64>,
    raw_y: Vec<f64>,
    /// `levels[k]` aggregates blocks of `2^(k + 1)` raw samples.
    levels: Vec<Vec<MinMaxBucket>>,
}

impl MinMaxPyramid {
    /// Build a complete power-of-2 min-max mipmap pyramid from monotonically increasing `x` and `y`.
    pub fn build(x: Vec<f64>, y: Vec<f64>) -> Self {
        let n = x.len().min(y.len());
        let raw_x = x[..n].to_vec();
        let raw_y = y[..n].to_vec();
        let mut levels: Vec<Vec<MinMaxBucket>> = Vec::new();

        if n >= 2 {
            // Level 0: pairs of 2 raw points
            let mut prev = Vec::with_capacity(n.div_ceil(2));
            let mut i = 0usize;
            while i < n {
                let end = (i + 2).min(n);
                let mut y_min = raw_y[i];
                let mut y_max = raw_y[i];
                let mut x_at_min = raw_x[i];
                let mut x_at_max = raw_x[i];
                for j in (i + 1)..end {
                    if raw_y[j] < y_min {
                        y_min = raw_y[j];
                        x_at_min = raw_x[j];
                    }
                    if raw_y[j] > y_max {
                        y_max = raw_y[j];
                        x_at_max = raw_x[j];
                    }
                }
                prev.push(MinMaxBucket {
                    x_start: raw_x[i],
                    x_end: raw_x[end - 1],
                    y_min,
                    y_max,
                    x_at_min,
                    x_at_max,
                });
                i = end;
            }
            levels.push(prev);

            // Subsequent levels merge pairs of buckets
            while levels.last().is_some_and(|l| l.len() > 2) {
                let src = levels.last().unwrap();
                let mut next = Vec::with_capacity(src.len().div_ceil(2));
                let mut k = 0usize;
                while k < src.len() {
                    if k + 1 < src.len() {
                        let a = src[k];
                        let b = src[k + 1];
                        let (y_min, x_at_min) = if a.y_min <= b.y_min {
                            (a.y_min, a.x_at_min)
                        } else {
                            (b.y_min, b.x_at_min)
                        };
                        let (y_max, x_at_max) = if a.y_max >= b.y_max {
                            (a.y_max, a.x_at_max)
                        } else {
                            (b.y_max, b.x_at_max)
                        };
                        next.push(MinMaxBucket {
                            x_start: a.x_start,
                            x_end: b.x_end,
                            y_min,
                            y_max,
                            x_at_min,
                            x_at_max,
                        });
                        k += 2;
                    } else {
                        next.push(src[k]);
                        k += 1;
                    }
                }
                levels.push(next);
            }
        }

        Self {
            raw_x,
            raw_y,
            levels,
        }
    }

    /// Number of raw samples in level 0.
    pub fn len(&self) -> usize {
        self.raw_x.len()
    }

    /// Whether the pyramid is empty.
    pub fn is_empty(&self) -> bool {
        self.raw_x.is_empty()
    }

    /// Number of mipmap levels built above raw data.
    pub fn num_levels(&self) -> usize {
        self.levels.len()
    }

    /// Query viewport `[x_start, x_end]` returning `<= ~2 * target_pixels` points while
    /// preserving the exact global and per-pixel minimum and maximum values!
    pub fn query_viewport(
        &self,
        x_start: f64,
        x_end: f64,
        target_pixels: usize,
    ) -> Vec<ViewportSample> {
        if self.raw_x.is_empty() || target_pixels == 0 || x_end < x_start {
            return Vec::new();
        }
        let n = self.raw_x.len();
        if x_end < self.raw_x[0] || x_start > self.raw_x[n - 1] {
            return Vec::new();
        }
        let i0 = self.raw_x.partition_point(|&x| x < x_start).saturating_sub(1);
        let i1 = self.raw_x.partition_point(|&x| x <= x_end).min(n);
        if i1 <= i0 {
            return Vec::new();
        }
        let span_pts = i1 - i0;

        // If raw span fits within 2 * target_pixels, emit raw samples directly
        if span_pts <= target_pixels.saturating_mul(2) || self.levels.is_empty() {
            return (i0..i1)
                .map(|i| ViewportSample {
                    x: self.raw_x[i],
                    y: self.raw_y[i],
                })
                .collect();
        }

        // Choose mipmap level k such that block size 2^(k+1) yields <= target_pixels buckets
        let ideal_stride = (span_pts as f64 / target_pixels as f64).max(2.0);
        let level_idx = ((ideal_stride.log2().ceil() as usize).saturating_sub(1))
            .min(self.levels.len() - 1);
        let stride = 1usize << (level_idx + 1);
        let lvl = &self.levels[level_idx];

        let b0 = (i0 / stride).min(lvl.len().saturating_sub(1));
        let b1 = i1.div_ceil(stride).min(lvl.len());

        let mut out = Vec::with_capacity((b1 - b0) * 2);
        for bucket in &lvl[b0..b1] {
            if bucket.x_end < x_start || bucket.x_start > x_end {
                continue;
            }
            if bucket.x_at_min <= bucket.x_at_max {
                out.push(ViewportSample {
                    x: bucket.x_at_min,
                    y: bucket.y_min,
                });
                if (bucket.x_at_max - bucket.x_at_min).abs() > 1e-15
                    || (bucket.y_max - bucket.y_min).abs() > 1e-15
                {
                    out.push(ViewportSample {
                        x: bucket.x_at_max,
                        y: bucket.y_max,
                    });
                }
            } else {
                out.push(ViewportSample {
                    x: bucket.x_at_max,
                    y: bucket.y_max,
                });
                out.push(ViewportSample {
                    x: bucket.x_at_min,
                    y: bucket.y_min,
                });
            }
        }
        out
    }
}
