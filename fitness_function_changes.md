# Fitness Function Changes and User Guide

This document summarizes the changes made to the fitness function in the Neuroptimus optimization framework, focusing only on user-facing aspects. It is intended as a practical guide for configuring and using the fitness functions, not as a developer design document.

---

## 1. Overview of Fitness Function Evolution


### 1.1. Original Approach
- **MSE (Mean Squared Error)**: Initially, the fitness function was a global MSE, treating all time points equally. This underweighted the biologically important initial transient as the plateau data points overweighted it significantly.


### 1.2. Windowed MSE (Current Default)
- **Windowed MSE**: The fitness is now computed as a weighted sum of MSEs over user-defined, non-overlapping time windows. Each window can have its own weight and normalization range.
- **Motivation**: Allows explicit emphasis on biologically important regions (e.g., dip, recovery) and reduces the optimizer's freedom to trade off critical features against less important regions.


### 1.3. Feature Penalties
- **Per-Window Features**: Each window can include additional penalties (e.g., min/max value, trend, dip existence) to enforce specific shape constraints. These penalties use different mathematical forms (quadratic, Huber, or saturating) depending on the feature (see Section 2.6 for details).
- **Extra Feature Windows**: Independent feature regions can be defined, overlapping or spanning multiple windows, to enforce global or local constraints (e.g., dip existence, timing). These also use the same penalty types as per-window features.
---

## 2.6. Feature Penalty Types and Rationale

Feature penalties in the windowed fitness function use different mathematical forms to provide the right optimization behavior for each type of constraint. Below is a summary of the main penalty types, which features use them, and the rationale for each:

### Quadratic Penalty
- **Form:** $\text{penalty} = \text{weight} \times (\text{observed} - \text{target})^2$
- **Used for:** Simple deviations where a symmetric, smooth pull toward the target is desired, and large deviations should be penalized increasingly strongly.
- **Example features:**
  - `max_value`, `min_value`, `trend_target` (when no tolerance is set)
- **Rationale:** Quadratic penalties are ideal when you want the optimizer to focus on minimizing the squared error, with no deadband or linear region. They provide a strong gradient both near and far from the target.

### Huber Penalty
- **Form:**
  - Quadratic inside a tolerance band: $|\Delta| \leq \text{tol}$
    $\rightarrow \text{penalty} = \text{weight} \times \left(\frac{\text{observed} - \text{target}}{\text{tol}}\right)^2$
  - Linear outside: $|\Delta| > \text{tol}$
    $\rightarrow \text{penalty} = \text{weight} \times (2 \times |\Delta|/\text{tol} - 1)$
- **Used for:** Most shape constraints, including:
  - `max_value`, `min_value`, `max_time`, `min_time`, `trend_target` (when `tol` or `tol_ms` is set)
- **Rationale:** The Huber penalty provides a quadratic well near the target (for fine-tuning) but transitions to a linear penalty for large deviations, preventing runaway gradients and making the optimization more robust to outliers or initial poor fits. The tolerance (`tol`) defines the width of the quadratic region.

### One-Sided Quadratic Penalty
- **Form:**
  - For lower/upper bounds: $\text{penalty} = \text{weight} \times \left(\frac{\max(0, \text{target} - \text{observed})}{\text{tol}}\right)^2$ (for lower bounds)
  - Or $\text{weight} \times \left(\frac{\max(0, \text{observed} - \text{target})}{\text{tol}}\right)^2$ (for upper bounds)
- **Used for:**
  - `min_span`, `max_span`, `dip_below_endpoints`
- **Rationale:** These features enforce that a value is at least (or at most) a certain amount. The penalty is only applied if the constraint is violated, and grows quadratically as the violation increases. This is useful for enforcing minimum dip depth, maximum oscillation, or similar constraints.

### Saturating (Soft-Barrier) Penalty
- **Form:** $\text{penalty} = \text{weight} \times \frac{\text{tol}^2}{\text{tol}^2 + \text{depth}^2}$
- **Used for:**
  - `dip_existence`
- **Rationale:** These features are used to force the optimizer out of flat or monotonic basins by rewarding the existence of a dip or bump anywhere in the window. The penalty is high when the feature is absent and decays rapidly as soon as any dip/bump appears, regardless of its exact depth. This creates a strong incentive to break symmetry and find the right topology, but does not over-penalize once the feature exists.

### Ca-Onset Penalty (Huber on Log-Ratio)
- **Form:**
  - $r = \ln(\text{ca}/\text{target})/\text{tol}$
  - If $|r| \leq 1$: $\text{penalty} = \text{weight} \times r^2$
  - Else: $\text{penalty} = \text{weight} \times (2|r| - 1)$
- **Rationale:** This penalty is symmetric in log-space, so over- and under-shooting the Ca target by the same factor are penalized equally. The Huber form ensures a strong pull when Ca is far from target, but does not dominate fine-tuning near the target.

---

## 2.7. Feature Penalty Configuration Example

Below is an example showing how to configure different feature penalties in a windowed fitness block:

```json
"windowed_fitness": [
  {"end_ms": 9120000.0, "weight": 15.0, "norm_range": 0.145,
   "features": {
     "max_value":    {"target": 0.596,  "tol": 0.02, "weight": 40.0},      // Huber
     "min_span":     {"target": 0.145,  "tol": 0.02, "weight": 80.0},      // One-sided quadratic
     "max_span":     {"target": 0.20,   "tol": 0.02, "weight": 20.0},      // One-sided quadratic
     "trend_target": {"target": -0.145, "tol": 0.03, "weight": 320.0}      // Huber
   }},
  {"end_ms": 9240000.0, "weight": 6.84, "norm_range": 0.098,
   "features": {
     "min_span":     {"target": 0.098,  "tol": 0.02, "weight": 20.0},      // One-sided quadratic
     "max_span":     {"target": 0.150,  "tol": 0.02, "weight": 15.0},      // One-sided quadratic
     "trend_target": {"target":  0.098, "tol": 0.03, "weight": 320.0}      // Huber
   }},
  {"end_ms": -1, "weight": 3.78, "norm_range": 0.122,
   "features": {
     "max_value":    {"target": 0.679,  "tol": 0.02, "weight": 30.0},      // Huber
     "min_span":     {"target": 0.122,  "tol": 0.02, "weight": 15.0},      // One-sided quadratic
     "max_span":     {"target": 0.18,   "tol": 0.02, "weight": 12.0},      // One-sided quadratic
     "trend_target": {"target": 0.13,   "tol": 0.03, "weight": 140.0}      // Huber
   }}
],
"extra_feature_windows": [
  {"start_ms": 9030000.0, "end_ms": -1,
   "features": {
     "dip_below_endpoints": {"target": 0.145, "tol": 0.02,  "weight": 80.0},   // One-sided quadratic
     "dip_existence":       {"tol": 0.005,"weight": 8000.0}                     // Saturating
   }}
]
```

---

### 1.4. Ca-Onset Penalty
- **Separate Penalty Term**: The Ca-onset penalty is now a distinct term, not mixed into the trace MSE. It penalizes deviation of the final Ca value from a target, using a log-ratio Huber penalty with configurable weight and tolerance.

---

## 2. How to Configure the Fitness Function

### 2.1. Selecting the Fitness Function

In your settings JSON, set:
```json
"feat_str": "Windowed MSE",
"feats": ["Windowed MSE"],
"weights": [1.0]
```

### 2.2. Defining Windows
- Add a `windowed_fitness` array, each entry specifying:
  - `end_ms`: End time (ms) for the window (last window: `-1` for trace end)
  - `weight`: Scalar weight for the window
  - `norm_range`: Normalization range (optional; defaults to full-trace range)
  - `features`: (optional) Shape constraints for this window

  Example:
  ```json
  "windowed_fitness": [
    {"end_ms": 9120000.0, "weight": 15.0, "norm_range": 0.145,
     "features": {"max_value": {"target": 0.596, "tol": 0.02, "weight": 40.0}}},
    {"end_ms": 9240000.0, "weight": 6.84, "norm_range": 0.098},
    {"end_ms": -1, "weight": 3.78, "norm_range": 0.122}
  ]
  ```

### 2.3. Adding Feature Penalties
- **Per-window**: Add a `features` block to any window. Supported keys include `max_value`, `min_value`, `min_time`, `min_span`, `max_span`, `trend_target`, `dip_below_endpoints`, `dip_existence`, etc.
- **Extra features**: Use `extra_feature_windows` for constraints that span or overlap windows.

  Example:
  ```json
  "extra_feature_windows": [
    {"start_ms": 9030000.0, "end_ms": -1,
     "features": {"dip_below_endpoints": {"target": 0.145, "tol": 0.02, "weight": 80.0}}}
  ]
  ```

### 2.4. Ca-Onset Penalty
- Add a `ca_onset_penalty` block:
  ```json
  "ca_onset_penalty": {"target": 0.7, "tol": 0.20, "weight": 200.0}
  ```
  - `target`: Desired Ca value (e.g., 0.7 for 70 nM/100)
  - `tol`: Log-ratio deadband (e.g., 0.20 for ±20%)
  - `weight`: Penalty strength (comparable to a window weight)

### 2.5. Example Minimal Settings Block
```json
{
  "feat_str": "Windowed MSE",
  "feats": ["Windowed MSE"],
  "weights": [1.0],
  "windowed_fitness": [
    {"end_ms": 9120000.0, "weight": 15.0, "norm_range": 0.145},
    {"end_ms": 9240000.0, "weight": 6.84, "norm_range": 0.098},
    {"end_ms": -1, "weight": 3.78, "norm_range": 0.122}
  ],
  "extra_feature_windows": [
    {"start_ms": 9030000.0, "end_ms": -1,
     "features": {"dip_below_endpoints": {"target": 0.145, "tol": 0.02, "weight": 80.0}}}
  ],
  "ca_onset_penalty": {"target": 0.7, "tol": 0.20, "weight": 200.0}
}
```

---

## 3. Best Practices and Tips

- **Start with default weights and adjust based on results.**
- **Use feature penalties to enforce critical biological features (e.g., dip existence, timing).**
- **Set Ca-onset penalty high enough to force Ca into the target range during scouting.**
- **Use denser experimental data (e.g., 6000 ms step) for smoother optimization.**
- **Visualize candidate traces and use analysis scripts to triage and select seeds for refinement.**
- **For refinement, use a lower sigma and, if needed, per-parameter scaling to allow broader search on key axes (e.g., Caflux).**

---

## 4. Analysis and Troubleshooting

- Re-score candidates under new fitness settings to evaluate the impact of changes before launching new runs.
- For troubleshooting, check per-window and per-feature penalty contributions to understand why a candidate is penalized.

---

*This guide will be updated as new features and best practices emerge. For detailed rationale and historical context, see the original OPTIMIZATION_DESIGN_DOCUMENT.md.*
