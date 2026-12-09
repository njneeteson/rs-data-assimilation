# The viewer

```sh
rsda view <case> [--views 1|2|4] [--frame N] [--screenshot out.png]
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
| Range | **this frame**, **robust (1–99 %)** (area-weighted percentiles; ignores a few extreme cells), **all frames**, or **manual** min/max |
| Symmetric about 0 | For signed fields (vorticity, Q, λ₂, velocity components) |
| Smooth | Point-interpolated (Gouraud) colours instead of flat cells |
| Isocontours | Any field, overlaid on the colour field. Number of levels, colour (black, white or by level), and range mode. |
| Mesh | Cell edges |
| Velocity arrows | A sampled vector plot of `U` |

Sensible defaults are chosen per field:

* signed fields (vorticity, Q, λ₂, `*_y`) use cool-warm, a robust symmetric range;
* peaked fields (swirling strength, FTLE) use inferno with a robust range;
* everything else uses viridis.

The colorbar and the probe show each field's SI unit, for example `p [Pa]` or `vorticity [1/s]`.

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
