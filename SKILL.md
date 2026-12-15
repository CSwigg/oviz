---
name: oviz
description: Build, extend and publish interactive 3D HTML figures of Milky Way data with Oviz. Covers star clusters, associations or stars traced back in time with galpy orbits (optionally in a spiral-arm potential), 3D dust and emission volumes, member stars on a sky view registered to Aladin Lite, published spiral arms, and saved views that play as a presentation. Use it whenever someone wants to visualize Gaia clusters, stellar orbits or tracebacks, 3D dust maps, or Galactic structure interactively, or wants to make, update, debug or share an Oviz figure or presentation, even if they don't say "Oviz".
---

# Oviz

Oviz turns tables of Galactic objects into one self-contained HTML file. Each
object's orbit is integrated with galpy over a time grid, and the result is
written as a WebGL2 viewer. In the figure, readers scrub time, orbit in 3D,
switch to the sky, inspect objects, lasso, and present saved views. Nobody
needs Python to open it.

The worked reference is `tests/main_figure_oct1.py` in the repository
(https://github.com/CSwigg/oviz; `tests/` is not part of a pip install). It
builds the "October 1 figure", live at
https://cswigg.github.io/cam_website/oviz_figures/oviz_oct1.html:
- young clusters integrated in a spiral potential;
- 3D dust and Hα volumes;
- Sky member stars;
- two published sets of spiral arms and two pulsar traces, all hidden until
  switched on.

Read it when you need a full-scale example. This file distils how it works.

## Setup

```bash
pip install git+https://github.com/CSwigg/oviz.git   # or: pip install -e . in a clone
```

Oviz needs Python ≥ 3.10; pip installs the rest (NumPy, pandas, Astropy,
galpy, SciPy, Matplotlib and a few small packages). Checking a figure needs a
browser (Chrome works headless). Sky imagery needs network access; the 3D
scene does not.

## 1. Prepare the data

Use a pandas DataFrame per group of objects, with these units and frames.
Getting them wrong silently produces wrong orbits.

| column | meaning |
| --- | --- |
| `x, y, z` | heliocentric Galactic Cartesian position, pc. x points to the Galactic centre, y to l = 90°, z to the north Galactic pole |
| `U, V, W` | heliocentric velocity, km/s, same axes. Not corrected for solar motion: Oviz applies Schönrich et al. (2010) itself |
| `name` | unique object name (used for search, links and member matching) |
| `age_myr` | age in Myr. Going back in time, each object fades out over the `fade_in_time` (default 5 Myr) before its birth |
| `n_stars` | optional: member count, for size scaling (`size_by_n_stars=True`) |

Objects without velocities (a fixed catalogue, a cloud outline) go in
`Layer(df, layer_name, assume_stationary=True)` (`from oviz import Layer,
LayerCollection`) instead of `Trace`.

## 2. Build the scene

```python
import numpy as np
from oviz import Scene3D, Trace, TraceCollection
from oviz.spiral_models import CASTRO_GINARD2021_ARMS, KHALIL2025_ARMS, khalil2025_potential

young = Trace(young_df, data_name="Clusters (< 15 Myr)", color="#ff0000", size_by_n_stars=True)
older = Trace(older_df, data_name="Clusters (< 60 Myr)", color="#2f80ff", size_by_n_stars=True)
scene = Scene3D(TraceCollection([older, young]), figure_theme="dark",
                potential=khalil2025_potential())   # omit for MWPotential2014

figure = scene.make_plot(
    time=np.arange(0, -61, -1.0),        # Myr; evenly spaced, must contain 0; 1 Myr steps are plenty
    galactic_mode=True,                  # Galaxy-scale guides (GC, radius rings)
    enable_sky_panel=True,               # the registered sky view
    volumes=[dust_volume],               # see section 3
    cluster_members_file="members.csv",  # see section 4
    show_cluster_members_in_sky=True,
    spiral_arm_models=(KHALIL2025_ARMS, CASTRO_GINARD2021_ARMS),  # hidden until toggled
)
figure.write_html("figure.html")
```

`make_plot` returns an `OvizFigure` (the WebGL2 viewer). Pass
`viewer="classic"` only if you need the older Three.js runtime's Slides or
Paper exports.

Other options worth knowing:
- `figure_theme`: `"dark"`, `"gray"`, `"light"` or `"solarized_light"`.
- `viewer_mode="detailed"`: open with every panel visible (default `"focus"`).
- `camera_anchor="lsr" | "sun" | "free"`: what the camera orbits and follows
  through time (default: the LSR).
- `show_sun=False`: leave out the Sun, which is added by default.
- `fade_in_time`: Myr over which objects fade in before their birth.

Potentials:
- The default is galpy's MWPotential2014 at R0 = 8.122 kpc, v0 = 236 km/s.
- `khalil2025_potential()` adds the Khalil et al. (2025) m = 2 and m = 3
  spirals. In the plane it reproduces their released SPIBACK model.
- Any galpy potential list works. The default reference frame (the LSR)
  always uses only its axisymmetric part, so the frame never wobbles.
- If you build galpy `SpiralArmsPotential` terms yourself, galpy negates N and
  alpha internally. Pass alpha = +pitch for trailing arms, and a density
  amplitude of K/(G·H·R0) for a Cox & Gomez depth K. `oviz.spiral_models`
  already does this.

## 3. Volumes (3D dust, emission, densities)

Each volume is a dict. Either point at a FITS cube:

```python
dust_volume = {"name": "Edenhofer+2024 Dust", "path": "mean_and_std_xyz.fits", "hdu": "MEAN",
               "max_resolution": 512, "opacity": 1.0, "samples": 200, "alpha_coef": 105,
               "colormap": "Greys", "vmin": 0, "vmax": 0.0385}
```

Or pass an array: `{"name": ..., "data": cube_zyx, "bounds": {"x": [-1250, 1250], "y": [...], "z": [...]}}`.
The cube is ordered (z, y, x) and the bounds are heliocentric pc.

- An array volume needs `bounds`. Without them each voxel counts as 1 pc
  around the Sun, so a 64³ cube spans only ±32 pc.
- A FITS cube takes its extent from the header (`CRPIX`, `CRVAL`, `CDELT` in
  pc on each axis) and ignores `bounds`. Without those keys it falls back to
  1 pc voxels. `clip_bounds` (same shape as `bounds`) crops it.
- `max_resolution` downsamples the cube. Keep cubes at or under 512³ for
  desktop and expect phones to stride further. Hidden or present-day-only
  volumes still ship in the file, so mind the size.

### KT maps and flow lines

A kinetic tomography (KT) map, gas density plus its line-of-sight velocity on
a heliocentric grid, has its own helper:

```python
from oviz.kt import read_kt_map

kt = read_kt_map("cubes_full_mean_std.h5")   # DIB density, v_los and the rotation residual
figure = scene.make_plot(
    time=time_myr,
    volumes=[kt.volume()],                   # opens coloured by v_los (RdBu_r)
    flows=[kt.flows(), kt.flows(field="residual", visible=False)],
)
```

- `read_kt_map` reads `(x, y, z)`-ordered HDF5 cubes on a Sun-centred grid
  with voxel sizes in `distances` (the DIB KT maps' layout). Other layouts go
  straight into `KTMap(density=..., velocity=..., residual=..., axes=(x, y, z))`
  with `(z, y, x)` arrays.
- `kt.volume()` is a volume dict whose opacity follows density and whose
  colour readers switch between the velocity, the residual and density
  (`color_by=` picks the opening one). It is block-averaged to
  `max_resolution` (velocities density-weighted).
- `kt.flows(field=...)` traces animated flow lines. A KT map measures only
  line-of-sight motion, so the lines run along sight lines: pulses leave the
  Sun where gas recedes and approach it where it approaches. Use
  `field="residual"` for motion relative to Galactic rotation. Both fade
  away from t = 0 and stay out of Sky view.
- Readers set each flow's colour, range, width, pulse speed, spacing and
  trail in the layers panel; States capture them.
- For a full 3D velocity field (for example a NIFTy reconstruction), use
  `oviz.viewer.flow.trace_streamlines` and `flow_layer` and pass the result
  in `flows=`.

## 4. Sky view members

`cluster_members_file` is a CSV (read with `pandas.read_csv`) with one row per
star:
- a cluster-name column (`name`, `cluster_name`, `cluster` or `group_name`)
  matching the traces' `name`, ignoring case and punctuation;
- sky coordinates in degrees: `l`/`b` or `ra`/`dec`;
- optionally `source_id`, `pmra`/`pmdec` (mas/yr), and `parallax` (mas) or a
  distance in pc (`distance_pc`, `r_med_geo`, `dist_pc` or `distance`; other
  names are ignored).

In Sky view each cluster marker crossfades into its members. Members never
appear in 3D, by design. A `ValueError` asking for "a readable
cluster_members_file" means the file could not be read, lacks the name or
coordinate columns, or no row matched a trace's object names.

## 5. Annotations

Labels, curves, arrows, bubbles and shells go in with `make_plot(annotations=[...])`.
Positions are pc in the figure's frame (heliocentric x, y, z at the present day):

```python
annotations = [
    {"kind": "shell", "center": [0, 0, 0], "radius": 150, "label": "Local Bubble", "present": True},
    {"kind": "arrow", "points": [[100, -300, 0], [50, -150, 20]], "color": "#ffd27a"},
    {"kind": "curve", "points": [[0, 0, 0], [200, 100, 50], [400, 0, 0]], "dash": "dash"},
    {"kind": "bubble", "center": [10, 0, 0], "radii": [30, 20, 10], "rot": [0, 0, 45]},
    {"kind": "text", "at": [300, 200, 0], "text": "Sco-Cen", "size": 16, "group": "Regions"},
    {"kind": "box", "center": [-200, 50, 0], "size": [300, 150, 80], "rot": [0, 0, 25], "select": "isolate"},
    {"kind": "curve", "points": [[0, -400, 0], [0, 400, 0]], "select": "highlight", "reach": 60},
]
```

- Kinds: `text`, `curve`, `arrow`, the ellipsoids `bubble`, `shell` and
  `wire` (`radius` or `radii` in pc), and `box` (`size`: edge lengths in pc).
  Shapes take `rot` in degrees about x, y, z.
- `select="highlight"` colours the objects a shape holds (a curve: within
  `reach` pc of it) like the annotation; `select="isolate"` shows only them.
  Both follow the objects through time.
- A shape's `label` adds a label at its centre, in the same key entry.
- Items with the same `group` share one key entry.
- `present: True` shows an item only around t = 0.
- Readers draw and edit annotations in the figure too: **K**, or the pen
  button. A label clicked onto a cluster follows that cluster's orbit, which
  Python input cannot do yet.

## 6. Saved views and presentation

Saved views ("States") capture the whole viewer: camera, time, layers,
styles, volumes, selection and Sky layers.
- **By hand:** open the figure, press **N** to save views and **Y** to open
  the story. **P** presents. **⌘S** saves a copy of the figure with its
  views, editable or present-only. **Shift+N** gives the view you are on
  the camera, time and layers you see; **Esc** leaves it.
- **From a script:** run the browser API on an open figure.
  - `Oviz.viewer.states.add()`, `.goTo(target)` and `.present()`. `goTo`
    takes a 1-based index, a view's id or name, or `"original"`.
    `.current()` is the view you are on (0 for none), `.leave()` leaves it
    and `.updateCurrent()` updates it.
  - `Oviz.viewer.getState()` and `applyState(s)`.
  - `Oviz.viewer.states.exportHtml({download: false})` returns the HTML of a
    figure that includes the views.
- **To share:** `Oviz.viewer.viewLink()` gives a link to one view;
  `presentationLink()` gives one that opens presenting all saved views.

**As a page's background:** write the figure with `OvizFigure(..., embed=True)`
(no title or search; the key lists only the layers in view) and load it in an
iframe with `?padding=top,right,bottom,left`: the CSS px the page's text
covers. The scene centres in the rest and the controls lay out there. Keep it
current from the page with `postMessage({type: "oviz", command: "setPadding",
args: [padding, {duration}]})`, and drive saved views with `goTo` and
`original`. The figure posts `oviz:ready` and `oviz:state`.
`tests/website_figure.py` builds the website's background this way.

## 7. Talks from saved views and text

A talk can live entirely in the figure's own interface: a list of saved
views, each with its words.

- **Shift+T** turns on text mode. The bar adds a title, text or a caption,
  fades the scene behind the view's words (◐, 0–90%), and a double-click on
  the view adds text there. Drag a box to move it (it snaps to the centre
  lines, the margins and other boxes; Alt drags freely), and pull its sides
  to change its width. Double-click a box to type. The small bar by the
  selected box sets the style, size, bold, italics, colour, font, lists and
  a glass panel. Its align row places the words in the box and lines boxes
  up with the view, or with each other when several are selected
  (Shift-click, ⌘A), and spaces three or more evenly. It also pins the box
  to a place in 3D (on a cluster it rides along) or back to the screen, the
  default.
- Words and drawings belong to the view you are on, and edits stay with it.
  **N** makes a new view after it from the 3D view you see. The new view
  starts without the words, plots and drawings of the one you were on; boxes
  marked **Keep on new views** come along and stay put between views.
  Changing a kept box changes it on the views after it that still show it.
  Off any view, N keeps what is on screen. **Esc** leaves a view: its words
  go, and the view keeps them. **P** presents the views. Boxes that keep
  their id glide to their new place and words; the rest fade.
- Text is sized on a 1920 × 1080 page scaled to the window, and each box is
  measured from its nearest corner or edge, so the layout holds on a laptop,
  a projector and a phone.
- `tests/oct16_sne_figure.py` builds a starting figure for the supernova
  talks: the October 16 figure plus the ccSN density, retraced in its
  spiral potential.
- **Plot widgets** put plots that are not 3D space beside the scene
  (`manifest.plots`, written by `oviz.slides.PlotWidgets`): `series`, `cmd`,
  `imf`, `minimap` and `image`. Each is a quiet floating panel in the
  Widgets menu (no title bar; its ⚙ and ✕ show on hover, pictures float
  without a panel) with a ⚙ menu (band, shading, colour, how dragging
  works, …), and
  each talks to the scene: the time cursor scrubs time, CMD and IMF stars
  find their 3D stars, a photo finds its cluster. `link` says what
  selecting a time range (⇧ drag) does: `{"range": "age-filter"}` dims the
  clusters not born then; `{"range": "kde-window", "volume": key}` shows
  that volume's events in exactly the range. Views save which plots are
  open, where (fractions of the window) and their settings.
- A view's **stage** (`ext.stage`, e.g. `{"left": 0.6}`) is the part of the
  window its plots cover: the scene centres in the rest and glides with the
  camera, while text and controls keep their places.
- Build a talk in Python with `Story`, `text_box`, `pinned_text` and
  `widget_at`, and put `story.to_json()` in the bundle's `states`:

```python
from oviz.slides import PlotWidgets, Story, pinned_text, text_box, widget_at

plots = PlotWidgets()
plots.data["sfr"] = {"t": t_myr, "median": sfr, "lo": lo, "hi": hi}
sfr = plots.add("sfr", "series", title="Star formation history", data="sfr",
                link={"range": "age-filter"}, options={"xRange": [0, -100]})
story = Story(transition=1.6)
story.view("Star formation bursts",
           scene={"only": ["Clusters (< 60 Myr)", "Sun"], "time": 0,
                  "camera": {"target": [0, 0, 0], "distance": 2600, "yaw": 90, "pitch": -62}},
           text=[text_box("Star formation bursts", 300, 20, 1300, 90, size=40)],
           widgets={sfr: widget_at(0.015, 0.11, 0.6, 0.85)}, stage={"left": 0.62})
plots.attach(bundle)
bundle.manifest["states"] = story.to_json()
```

- When a story's views carry text, presenting tucks the bottom card away
  until the pointer moves. `tests/ii8_talk_story.py` builds a 55-view talk
  this way.

## 8. Slide decks: a talk inside the figure

A `Deck` (`oviz/slides.py`) turns a figure into a presentation. Each slide is
a 3D scene plus text, images, shapes and plots on a 1920 × 1080 page that
scales to the window; the 3D view stays live between slides.

```python
from oviz import OvizFigure
from oviz.slides import Deck

deck = Deck(title="My talk", theme={"font": "mono"})
deck.data["sfr"] = {"t": t_myr, "median": sfr, "lo": lo, "hi": hi}
s = deck.slide(scene={"time": -20, "only": ["Clusters", "Sun"],
                      "camera": {"target": [0, 0, 0], "distance": 3500, "yaw": 90, "pitch": -75},
                      "global": {"coRotate": 1}},
               padding={"left": 1150})
s.text("Twenty million years ago", 80, 60, 1000, 110, size=56, weight=700)
s.plot("series", 40, 180, 1080, 820, data="sfr", options={"xRange": [0, -100]})
OvizFigure(bundle=bundle, deck=deck).write_html("talk.html")
```

- **Scenes** patch the opening view: `camera` (eye/target, or target,
  distance, yaw and pitch in degrees; negative pitch looks down), `time`
  (Myr), `only` / `show` / `hide` (layer keys or names), per-layer
  `traces` / `volumes` / `images` state, `global` (e.g. `autoOrbit`,
  `coRotate`), `anchor`. A full State (`Oviz.viewer.getState()`) works too.
- **Elements** keep their place when their `id` repeats on the next slide
  (they glide); others fade. `build=n` reveals an element on click n.
- **Plots** are linked to the scene: `series` (a time cursor; dragging
  scrubs time), `cmd` and `imf` (stars that die or explode as time moves;
  hovering highlights them in 3D) and `minimap` (where the co-rotating
  frame sits in the Galaxy).
- `padding` (page units) centres the 3D view in the part the slide's panels
  leave free; `background` draws an image behind the 3D view.
- `global.coRotate` (0…1) turns the view with the Galaxy, so a co-rotating
  frame's structure stays put while time runs (scenes give the rate as
  `volumes.co_rotation_rate_rad_per_myr`).
- In the browser: arrows, Space or a clicker move through the slides; **G**
  shows them all, **N** the notes, **E** edits in place (drag, resize,
  double-click to type, add text, images, shapes and plots, "Use this view",
  reorder in the list); **⌘S** saves the figure with the deck. **Esc** or
  **P** leaves the slides; **P** brings them back.
- **H** opens the presenter view, a second window for the laptop screen. It
  shows the notes (large; Edit or a double-click changes them), the next
  slide, the slide and build counter, a timer, and previous / next. Keys,
  clicks and a clicker in either window move both. Open it before putting
  the figure fullscreen on the projector.
- `oviz/keynote.py` reads a Keynote file's words, images and masks
  read-only; `tests/ii8_talk.py` rebuilds a 55-slide talk with it.

## 9. Large builds: science once, viewer many times

When data processing dominates (catalogue joins, orbit integration, volume
resampling), run it once and keep the result as a classic-format source
figure. The viewer is then regenerated from that source in seconds:

```python
from oviz import OvizFigure
from oviz.viewer import compile_scene_spec, read_legacy_scene_spec

scene.make_plot(..., viewer="classic").write_html("science_source.html")   # slow, once

spec = read_legacy_scene_spec("science_source.html")                        # fast, every time
# ...edit spec here: add traces, provenance, visibility...
OvizFigure(bundle=compile_scene_spec(spec), mode="focus", camera_anchor="lsr").write_html("figure.html")
```

Without edits, `oviz.upgrade_html("science_source.html", "figure.html")` does
the same. `python -m oviz.viewer.upgrade old.html new.html` also converts
figures made by older Oviz versions, saved views included. For a small edit to
a fresh figure, change `figure.scene_spec` before `write_html`.

To add objects whose tracks come from elsewhere, such as the October 1
pulsars traced back along their proper motions, add them to every frame of the
spec before compiling. `add_pulsar_traces` in `tests/main_figure_oct1.py`
shows the shape. Keep one stable `key` per trace, give it a legend item, and
set it to `"legendonly"` in every `group_visibility` entry so it starts
hidden. The figure embeds the spec's `provenance` verbatim, so record input
files by name and hash, not by local path.

## 10. Verify before you share

1. If you changed Oviz itself, run its tests: `pytest -q tests` and
   `node --test tests/viewer_js/*.test.mjs`.
2. Open the figure in a real browser with a real window size. A zero-size
   hidden iframe breaks Aladin. Check that:
   - the console is clean;
   - layers toggle from the key;
   - scrubbing time moves the objects;
   - Sky view loads its survey;
   - every saved view restores.
3. Check the HTML size. Under about 30 MB stays pleasant on phones.
4. If you changed the potential, compare a few tracks with the baseline. The
   present day must be identical; the past should differ smoothly.

## Pitfalls

- A time grid without 0 raises an error; an unevenly spaced one fails in
  galpy.
- Velocities already corrected to the LSR or Galactic rest frame give wrong
  orbits. Oviz expects heliocentric UVW.
- Duplicate object names pass silently but confuse member matching, search
  and links.
- A member distance in kpc, or under an unrecognised column name, is read
  wrongly or ignored without a warning.
- Large HTML files are slow on phones. Keep volumes compact (`max_resolution`)
  and leave rarely used layers out rather than hidden.
