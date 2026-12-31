use serde::{Deserialize, Serialize};

use crate::error::ChromModelError;

/// Piecewise monotonic time-to-volume mapping computed by trapezoid integration
/// of a dynamic pump flow profile:
///
/// $$V(t) = \int_{t_{\text{inj}}}^{t} F(\tau)\,d\tau$$
///
/// Handles pressure-throttled variable flow accurately and auto-zeros volume at
/// `injection_time_min` so `time_to_volume_ml(injection_time_min) == 0.0`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TimeVolumeMap {
    /// Strictly increasing time knots in minutes.
    pub times_min: Vec<f64>,
    /// Flow rate at each time knot in mL/min (non-negative).
    pub flow_ml_min: Vec<f64>,
    /// Cumulative volume zeroed at `injection_time_min`, in mL.
    pub volumes_ml: Vec<f64>,
    /// Injection event timestamp in minutes.
    pub injection_time_min: f64,
    /// Absolute cumulative volume elapsed prior to `injection_time_min`, in mL.
    pub pre_injection_volume_ml: f64,
}

impl TimeVolumeMap {
    /// Build a monotonic `TimeVolumeMap` by trapezoid integration of a dynamic flow profile.
    pub fn from_flow_profile(
        times_min: &[f64],
        flow_ml_min: &[f64],
        injection_time_min: f64,
    ) -> Result<Self, ChromModelError> {
        if times_min.len() != flow_ml_min.len() || times_min.len() < 2 {
            return Err(ChromModelError::InvalidSeriesLength(format!(
                "times ({}) and flow ({}) must match and have >= 2 points",
                times_min.len(),
                flow_ml_min.len()
            )));
        }
        if !injection_time_min.is_finite() {
            return Err(ChromModelError::NonFiniteValue {
                field: "injection_time_min".into(),
                index: 0,
            });
        }

        let mut total_positive_flow = 0.0_f64;
        for (i, (&t, &f)) in times_min.iter().zip(flow_ml_min.iter()).enumerate() {
            if !t.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "times_min".into(),
                    index: i,
                });
            }
            if !f.is_finite() {
                return Err(ChromModelError::NonFiniteValue {
                    field: "flow_ml_min".into(),
                    index: i,
                });
            }
            if f < 0.0 {
                return Err(ChromModelError::NegativeFlow { value: f, index: i });
            }
            if i > 0 && t <= times_min[i - 1] {
                return Err(ChromModelError::NonMonotonicTime { index: i });
            }
            total_positive_flow += f;
        }

        if total_positive_flow <= 0.0 {
            return Err(ChromModelError::ZeroFlow);
        }

        // Compute raw cumulative volume starting from 0.0 at times_min[0]
        let mut raw_volumes = Vec::with_capacity(times_min.len());
        raw_volumes.push(0.0);
        for i in 1..times_min.len() {
            let dt = times_min[i] - times_min[i - 1];
            let dv = 0.5 * (flow_ml_min[i - 1] + flow_ml_min[i]) * dt;
            raw_volumes.push(raw_volumes[i - 1] + dv);
        }

        if *raw_volumes.last().unwrap_or(&0.0) <= 0.0 {
            return Err(ChromModelError::ZeroFlow);
        }

        // Evaluate exact cumulative volume at injection_time_min
        let v_inj = eval_raw_volume(times_min, flow_ml_min, &raw_volumes, injection_time_min);
        let volumes_ml: Vec<f64> = raw_volumes.into_iter().map(|v| v - v_inj).collect();

        Ok(Self {
            times_min: times_min.to_vec(),
            flow_ml_min: flow_ml_min.to_vec(),
            volumes_ml,
            injection_time_min,
            pre_injection_volume_ml: v_inj,
        })
    }

    /// Convenience builder for a constant pump flow rate.
    pub fn from_constant_flow(
        start_min: f64,
        end_min: f64,
        flow_ml_min: f64,
        injection_time_min: f64,
    ) -> Result<Self, ChromModelError> {
        if !start_min.is_finite() || !end_min.is_finite() || end_min <= start_min {
            return Err(ChromModelError::InvalidSeriesLength(
                "end_min must be finite and strictly greater than start_min".into(),
            ));
        }
        Self::from_flow_profile(&[start_min, end_min], &[flow_ml_min, flow_ml_min], injection_time_min)
    }

    /// Re-zero this map around a new `injection_time_min` without losing flow fidelity.
    pub fn with_injection_zero(&self, injection_time_min: f64) -> Result<Self, ChromModelError> {
        Self::from_flow_profile(&self.times_min, &self.flow_ml_min, injection_time_min)
    }

    /// Map a time in minutes to injection-zeroed elution volume in mL using exact
    /// piecewise-linear flow integration (quadratic inside variable-flow intervals).
    pub fn time_to_volume_ml(&self, t_min: f64) -> Result<f64, ChromModelError> {
        if !t_min.is_finite() {
            return Err(ChromModelError::NonFiniteValue {
                field: "t_min".into(),
                index: 0,
            });
        }
        if self.times_min.len() < 2 {
            return Err(ChromModelError::InvalidSeriesLength(
                "TimeVolumeMap has fewer than 2 knots".into(),
            ));
        }
        let v_raw = eval_raw_volume_with_offset(
            &self.times_min,
            &self.flow_ml_min,
            &self.volumes_ml,
            t_min,
        );
        Ok(v_raw)
    }

    /// Invert an injection-zeroed elution volume (mL) back to time in minutes.
    ///
    /// Handles variable-flow intervals by solving the exact quadratic
    /// $\frac{1}{2} s (\Delta t)^2 + F_0 \Delta t - \Delta V = 0$ where
    /// $s = (F_1 - F_0)/(t_1 - t_0)$, and falls back safely to linear inversion
    /// when flow is constant.
    pub fn volume_to_time_min(&self, v_ml: f64) -> Result<f64, ChromModelError> {
        if !v_ml.is_finite() {
            return Err(ChromModelError::NonFiniteValue {
                field: "v_ml".into(),
                index: 0,
            });
        }
        if self.volumes_ml.len() < 2 {
            return Err(ChromModelError::InvalidSeriesLength(
                "TimeVolumeMap has fewer than 2 knots".into(),
            ));
        }
        let v_min = self.volumes_ml[0];
        let v_max = *self.volumes_ml.last().unwrap_or(&v_min);

        // Allow slight extrapolation outside bounds using boundary flow rate if positive
        if v_ml < v_min {
            let f0 = self.flow_ml_min[0];
            if f0 > 0.0 {
                return Ok(self.times_min[0] + (v_ml - v_min) / f0);
            }
            return Err(ChromModelError::OutOfRange {
                axis: "volume_ml".into(),
                value: v_ml,
                min: v_min,
                max: v_max,
            });
        }
        if v_ml > v_max {
            let flast = *self.flow_ml_min.last().unwrap_or(&0.0);
            if flast > 0.0 {
                let tlast = *self.times_min.last().unwrap_or(&0.0);
                return Ok(tlast + (v_ml - v_max) / flast);
            }
            return Err(ChromModelError::OutOfRange {
                axis: "volume_ml".into(),
                value: v_ml,
                min: v_min,
                max: v_max,
            });
        }

        // Binary search for the first interval [idx, idx+1] containing v_ml
        let pos = self.volumes_ml.partition_point(|&v| v < v_ml);
        if pos == 0 {
            return Ok(self.times_min[0]);
        }
        let idx = (pos - 1).min(self.volumes_ml.len() - 2);
        let t0 = self.times_min[idx];
        let t1 = self.times_min[idx + 1];
        let v0 = self.volumes_ml[idx];
        let v1 = self.volumes_ml[idx + 1];
        let f0 = self.flow_ml_min[idx];
        let f1 = self.flow_ml_min[idx + 1];

        let dv_total = v1 - v0;
        let dv = (v_ml - v0).clamp(0.0, dv_total);
        if dv_total <= 1e-15 {
            return Ok(t0);
        }

        let dt_total = t1 - t0;
        let slope = (f1 - f0) / dt_total;
        if slope.abs() <= 1e-12 {
            // Constant flow on this segment
            let f_avg = 0.5 * (f0 + f1);
            if f_avg <= 1e-15 {
                return Ok(t0);
            }
            return Ok(t0 + dv / f_avg);
        }

        // Solve 0.5 * slope * dt^2 + f0 * dt - dv = 0 with dt in [0, dt_total]
        // using the cancellation-free Citardauq form: dt = 2 * dv / (f0 + sqrt(f0^2 + 2 * slope * dv))
        let disc = (f0 * f0 + 2.0 * slope * dv).max(0.0);
        let denom = f0 + disc.sqrt();
        let dt = if denom > 1e-15 {
            (2.0 * dv) / denom
        } else if slope > 0.0 {
            (2.0 * dv / slope).max(0.0).sqrt()
        } else {
            0.0
        };
        Ok(t0 + dt.clamp(0.0, dt_total))
    }

    /// Total elapsed volume across the entire mapped time span, in mL.
    pub fn total_volume_ml(&self) -> f64 {
        match (self.volumes_ml.first(), self.volumes_ml.last()) {
            (Some(&a), Some(&b)) => b - a,
            _ => 0.0,
        }
    }
}

fn eval_raw_volume(times: &[f64], flows: &[f64], vols: &[f64], t: f64) -> f64 {
    eval_raw_volume_with_offset(times, flows, vols, t)
}

fn eval_raw_volume_with_offset(times: &[f64], flows: &[f64], vols: &[f64], t: f64) -> f64 {
    let n = times.len();
    if t <= times[0] {
        return vols[0] + flows[0] * (t - times[0]);
    }
    if t >= times[n - 1] {
        return vols[n - 1] + flows[n - 1] * (t - times[n - 1]);
    }
    let pos = times.partition_point(|&tk| tk < t);
    let idx = pos.saturating_sub(1).min(n - 2);
    let t0 = times[idx];
    let t1 = times[idx + 1];
    let f0 = flows[idx];
    let f1 = flows[idx + 1];
    let dt = t - t0;
    let frac = dt / (t1 - t0);
    let f_at_t = f0 + frac * (f1 - f0);
    vols[idx] + 0.5 * (f0 + f_at_t) * dt
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn variable_flow_integral_and_inverse_roundtrip() {
        // Pressure throttles flow from 1.0 down to 0.5 mL/min between 2 and 6 min, then recovers to 1.0
        let times = [0.0, 2.0, 4.0, 6.0, 10.0];
        let flows = [1.0, 1.0, 0.5, 0.5, 1.0];
        let map = TimeVolumeMap::from_flow_profile(&times, &flows, 2.0).unwrap();

        // Injection zero check
        assert!((map.time_to_volume_ml(2.0).unwrap()).abs() < 1e-12);
        // From 2 to 4: avg flow 0.75 * 2 = 1.5 mL
        assert!((map.time_to_volume_ml(4.0).unwrap() - 1.5).abs() < 1e-12);
        // From 4 to 6: avg flow 0.5 * 2 = 1.0 mL -> cumulative 2.5 mL
        assert!((map.time_to_volume_ml(6.0).unwrap() - 2.5).abs() < 1e-12);
        // From 6 to 10: avg flow 0.75 * 4 = 3.0 mL -> cumulative 5.5 mL
        assert!((map.time_to_volume_ml(10.0).unwrap() - 5.5).abs() < 1e-12);

        // Inverse round-trip at arbitrary interior points
        for &t in &[0.5, 2.0, 3.25, 5.1, 7.8, 9.9] {
            let v = map.time_to_volume_ml(t).unwrap();
            let t_back = map.volume_to_time_min(v).unwrap();
            assert!((t - t_back).abs() < 1e-9, "t={t}, t_back={t_back}");
        }
    }

    #[test]
    fn rejects_all_zero_flow() {
        let err = TimeVolumeMap::from_flow_profile(&[0.0, 5.0, 10.0], &[0.0, 0.0, 0.0], 0.0)
            .unwrap_err();
        assert_eq!(err, ChromModelError::ZeroFlow);
    }
}
