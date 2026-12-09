# The viewer

```sh
rsda view <case> [--views 1|2|4] [--frame N] [--screenshot out.png]
          [--non-dimensional] [--rulers off|m|l]
          [scripting options: see "Saving images"]
```

The viewer reads `mesh/mesh.rsm`, `results/flow.pvd` and `results/flow_*.vtu`, and, for the
history plot, `results/forces.csv` and `results/residuals.csv`. It writes nothing except PNGs
you ask for, and it has no configuration or cache files of its own (D-006). Results written by
other tools in the same format display as well.

![viewer with four views](images/viewer.png)

## Layout

```text
+-----------------------------------------------------------------------------+
| layout 1 | 2↔ | 2↕ | 4   sync pan/zoom  body  fit   history off above below |
|                                               save PNG  export all frames   |
+-----------+-----------------------------------------------------------------+
| View 1    |  view 1               |  view 2                                 |
|  colour   |                       |                                         |
|  contours |-----------------------+-----------------------------------------|
| View 2 .. |  view 3               |  view 4                                 |
+-----------+-----------------------------------------------------------------+
| forces | residuals   Cx  Cy ... log y  full range    Cx = 1.348  Cy = 0.017 |
|  ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~o~~~~~~~~~ |
+-----------------------------------------------------------------------------+
| |< < play > >|  fps  loop  time slider               t = ... s (n/N)        |
| probe: x = ... m, y = ... m   |U| [m/s] = ...   p [Pa] = ...   ...          |
+-----------------------------------------------------------------------------+
```

* **Layouts**: 1 view, 2 side by side, 2 stacked, or a 2×2 grid. Each view has its own settings
  panel on the left.
* **Synced cameras** (on by default): panning or zooming one view moves all of them.
* **body** zooms to the body and the near wake (double-clicking a view does the same). **fit**
  shows the whole domain.
* **reload results** picks up files written by a run that is still going.

## Per-view settings

| Setting | Options |
|---|---|
| Colour field | Any cell field in the files. Vector fields appear as `\|U\|`, `U_x`, `U_y`. Includes `p`, `vorticity`, `Q`, `lambda2`, `swirling_strength`, `ftle_backward`/`ftle_forward` (after `rsda post --ftle`), `k`, `omega`, `nut`. |
| Colormap | viridis, plasma, inferno, magma, cividis, turbo, cool-warm, red-blue, grey, jet; with **reverse** |
| Range | **this frame**, **robust (1–99 %)** (area-weighted percentiles; ignores a few extreme cells), **all frames**, or **manual** min/max, entered in the units shown (SI or non-dimensional) |
| Symmetric about 0 | For signed fields (vorticity, Q, λ₂, velocity components) |
| Smooth | Point-interpolated (Gouraud) colours instead of flat cells |
| Isocontours | Any field, overlaid on the colour field. Number of levels, colour (black, white or by level), and range mode. |
| Mesh | Cell edges |
| Velocity arrows | A sampled vector plot of `U` |

Sensible defaults are chosen per field:

* signed fields (vorticity, Q, λ₂, velocity components `*_x`, `*_y`) use cool-warm, a robust symmetric range;
* peaked fields (swirling strength, FTLE) use inferno with a robust range;
* everything else uses viridis.

The colorbar and the probe show each field's SI unit, for example `p [Pa]` or `vorticity [1/s]`,
or its non-dimensional group (next section).

## Units, reference values and rulers

**values: SI | non-dim** in the top bar switches every number on screen (colour bars, probe,
manual ranges, time) between SI and non-dimensional values:

| Quantity | Shown as |
|---|---|
| velocity (`\|U\|`, `U_x`, `U_y`) | `U / U_ref` |
| pressure | `Cp = (p − p_ref) / (½ ρ U²)` |
| 1/s (vorticity, ω, swirling strength, FTLE) | `ω L / U` |
| 1/s² (Q, λ₂) | `Q (L / U)²` |
| k | `k / U²` |
| ν_t | `ν_t / ν` |
| time | `t U / L` |

The reference values come from `case.toml`: `[reference] length` (or the body's or block mesh's
reference length), `[reference] velocity`, `[fluid] density` and viscosity, and `p_ref = 0`, the
solver's gauge level. **Units and reference values** at the top of the side panel shows them, with
the derived `½ρU²`, `L/U` and `Re = UL/ν`. Any of them can be edited there (for example `p_ref` to
the free-stream pressure, or `U` to a lid or bulk speed), and **reset to case values** restores
them. Edits last for the session; the case file is not changed.

The mapping is order-preserving, so colours, contours and ranges are the same in both modes; only
the numbers and labels change. Manual colour ranges are typed in the units shown and kept when
switching modes (a manual Cp range of −1 to 1 shows as the equivalent Pa range in SI).

**rulers: off | m | x/L** adds coordinate rulers along the bottom and left edge of every view,
in metres or in reference lengths. Ticks follow a 1-2-5 spacing that adapts to the zoom. Rulers
appear in saved PNGs. `--non-dimensional` and `--rulers m|l` start the viewer in those modes,
for scripted screenshots too.

## Controls

| Input | Action |
|---|---|
| Drag | Pan |
| Mouse wheel | Zoom about the cursor |
| Double-click | Zoom to the body |
| Hover | Probe: position in metres and the values of every shown field in the cell under the cursor |
| Space | Play/pause |
| ← / → | Previous/next frame |
| Home / End | First/last frame |

The bottom bar has the playback buttons (first, previous, play, next, last), the frame rate,
looping and a time slider. Frames load in a background thread and are cached, so scrubbing stays
responsive.

## History plot

The history plot shows `forces.csv` (pressure and viscous forces, and the coefficients Cx and
Cy) or `residuals.csv` (initial residuals) against time, in sync with the views:

* **history plot: off / above / below** in the top bar puts it in a resizable panel above or
  below the views. It is shown below by default when the case has a `forces.csv`.
* Each plotted curve has a **marker at the time of the frame on screen**, and the legend above
  the plot gives the values there (`Cx = 1.348   Cy = 0.017`). The values are interpolated
  between the rows of the CSV, which has one row per time step.
* **Click or drag** on the plot to jump to the saved frame nearest that time (this pauses
  playback).
* Check boxes pick the columns. **log y** suits residuals. The y axis ignores the extreme 1 % of
  values at each end, so an impulsive start-up spike does not flatten the rest of the history;
  **full range** fits all values.

## Saving images

* **save PNG** writes the current window to `results/snapshots/view_NNNNN.png`.
* **export all frames** steps through every frame and writes
  `results/snapshots/frames/frame_NNNNN.png`, for making an animation, e.g.
  `ffmpeg -framerate 15 -i frame_%05d.png -pix_fmt yuv420p out.mp4`.
* `--screenshot out.png` saves one frame without interaction and exits. It shows the last frame,
  or `--frame N`, with `--views` views. This is useful for scripts and reports.
* `--export-frames <dir>` saves a PNG of every frame from `--frame N` (default the first) and
  exits; assemble them with ffmpeg or `scripts/make_gif.py`.

Options that set up the window for figures and animations:

| Option | Effect |
|---|---|
| `--views-only` | Only the views: no bars, side panel or history plot |
| `--window W,H` | Window size in points (default 1400,900) |
| `--views 2 --stacked` | Two views one above the other, for long domains |
| `--field NAME` | Colour field of the next view, repeated per view (`none` for no colour) |
| `--contour NAME` | Contour field of the next view, repeated per view |
| `--range=MIN,MAX` | Manual colour range of the next view, in the units shown |
| `--mesh` | Draw the mesh in every view |
| `--region=XMIN,XMAX,YMIN,YMAX` | First region shown, in metres |
| `--non-dimensional`, `--rulers m\|l` | Values and rulers, as in the top bar |

Use `=` for values that start with a minus sign. The figures in
[validation.md](validation.md#making-the-figures) were made this way.
