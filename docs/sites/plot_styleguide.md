# Plot style guide

ASC-ODE plots use a consistent style so numerical trajectories, exact solutions, and error trends are easy to compare. The shared settings and colors are defined in `plot/style.py`; reusable loaders and chart helpers are in `plot/plot_helper.py`.

```{image} ../pictures/ex_17_2/phase.png
:alt: ASC-ODE mass-spring phase portrait with a numerical path, exact path, and marked initial state
:width: 70%
:align: center
```

## Visual language

- Use a white plotting area, restrained gray axes, and a light gray grid.
- Use the shared blue (`BLUE`, `#2D7BE0`) for a main numerical solution and charcoal (`CHARCOAL`, `#555555`) with a dashed line for an exact or reference solution.
- For multiple numerical methods, use the shared `SERIES_PALETTE` and keep each method's color consistent across figures. Use line style or markers as an additional distinction.
- Use the shared typography, line widths, and grid by calling `apply_plot_style()` before creating figures. The helper module applies it on import.
- Label axes with the variable and, where relevant, units. Add a legend when multiple series appear; use meaningful labels such as “Explicit Euler” and “Exact solution.”
- Mark initial or final states when they clarify the trajectory. Keep titles concise and let captions explain the experiment.

## Plot types

**Time histories** show state components against time. Use separate panels when components have different units or scales; if they share one axis, explain how color, shade, and legend entries map to components and methods.

**Phase plots** show one state component against another. Mark the initial condition and, when useful, the computed endpoint. Equal axis scaling is only appropriate when it supports the interpretation of the quantities.

**Convergence plots** show maximum error against the step size $\tau_N=T/N$ on logarithmic axes. Include expected-order reference slopes, and state how error and observed order are defined in the surrounding text. Put the step-count values in the plot title; for a single run, include the specific count in the legend, such as $\tau_{64}=4\pi/64$.

## Reusing the project helpers

The helpers in `plot/plot_helper.py` load named-column CSV data, save figures at 250 dpi with tight bounds, and create time-history, phase, and convergence plots. See `experiments/ex_17_2/run.py` for the experiment-specific workflow. For custom plots:

```python
from plot.style import BLUE, CHARCOAL, apply_plot_style

apply_plot_style()
# Create the figure with Matplotlib, using the shared colors and labels.
```

Save documentation figures as PNG at 200 dpi or higher; use SVG or PDF when vector output is useful. Use descriptive filenames and check that text and line styles remain legible at the size shown in the documentation.
