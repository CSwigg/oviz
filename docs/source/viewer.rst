The Oviz viewer
===============

Every figure is one standalone HTML file. Open it in a modern browser (Chrome,
Edge, Firefox, Safari 16.4+) from disk or any static host. The 3D scene renders
offline; Sky backgrounds stream from HiPS servers through Aladin Lite.

``make_plot`` writes this viewer by default. ``viewer="classic"`` writes the
previous Three.js runtime byte for byte; Slides and Paper exist only there.


Controls
--------

=====================  ==========================================================
Navigate               Drag to orbit, right- or Ctrl-drag to pan, scroll or
                       middle-drag to zoom. Hold **W A S D** to orbit and tilt,
                       **Shift + W A S D** to fly, **Q E** to zoom, **R F** to move
                       up and down. **O** auto-orbits, **Home** resets.
Time                   **Space** plays, **← →** step (Shift: five frames),
                       **< >** change speed, **0** returns to today, **J** draws
                       motion trails.
Inspect                Click an object for its details; Shift-click a second one to
                       measure. Double-click an object to follow it, elsewhere to
                       return to the LSR.
Select                 Shift-drag (or **L**) to lasso; **C** toggles the filter,
                       **⌘Z** undoes. A lasso also clips the dust outside it.
Search                 **⌘K** or **/** searches objects (with catalogue aliases),
                       layers, views and actions; *Find … on the sky* asks SIMBAD.
Layers                 **1–9** toggle, Shift + number or double-click solos, **T**
                       hides or restores all, **[ ]** resize points, **Shift + L**
                       opens the layers panel.
Sky                    **V** flies to the Sun and looks out; **Shift + B** picks the
                       background survey.
Views                  **N** saves a view (on a view: a new one without its words),
                       **Shift + N** updates the view you are on, **Esc** leaves
                       it, **Y** opens the story, **P** presents.
Annotate               **K** (or the pen button) draws labels, curves, arrows,
                       bubbles, shells and boxes in 3D. Drag handles to move,
                       bend and resize, the ↻ handle to turn a shape (Shift:
                       spin it in the view); **Shift**-drag moves along the line
                       of sight; **⌘Z** undoes; **Esc** finishes.
Capture and share      **I** saves a PNG (up to 4×); the capture menu records MP4 or
                       WebM; *Copy link* shares the current view.
Display                **G** grid, **B** Sky background, **Z** hides the interface,
                       **M** fullscreen, **U** switches Focus/Detailed mode,
                       **?** lists every shortcut.
=====================  ==========================================================

On touch screens panels become bottom sheets, key rows take a tap (toggle), a
long press (solo) or *Hide all*, a lasso is one finger stroke, and a button
beside search hides the interface.


Concepts
--------

**Time.** Positions are interpolated between stored frames on the GPU, so
playback is smooth at any speed. The time slider shows when the visible objects
were born and marks today and every saved view.

**Camera anchor.** Oviz scenes are centred on the Local Standard of Rest: the
frame follows a circular reference orbit, so the LSR stays at the origin. The
camera orbits and zooms about its anchor and moves with it through time, while
the Sun and the clusters move around it. The anchor is the LSR by default; the
Sun, any followed object, or none (*Free*) are alternatives under *Display
settings* or ``make_plot(camera_anchor=...)``. Pans keep the anchor; **Home**
re-anchors.

**Sky view.** The 3D scene is registered exactly to Aladin Lite (TAN
projection, matching centre, field and Galactic-north-up orientation). Cluster
markers crossfade into their member stars, which inherit their cluster's orbit,
birth time, visibility and colour, and can show motion arrows. The background
picker orders whole-sky surveys by wavelength, crossfades between neighbours,
and searches every CDS survey; the sky lens shows another survey inside a
circle; right-click asks SIMBAD what is there. The Sun is not drawn in Sky view.
Today's surveys fade out as time moves away from the present.

**Views and presenting.** A view (a *State*) captures the whole viewer:
camera and anchor, time, mode, layer and volume styles, Sky layers, filters,
lasso selection, widgets and display settings. Transitions animate every
continuous property and land exactly; lasso selections crossfade. While
presenting, only the layers in view are listed in a quiet key. ⌘S saves the
figure with its views; *Export presentation* writes a present-only copy.
Unsaved edits autosave in the browser.

**Links.** *Copy link* stores the current view as a compressed difference from
how the figure opens (typically a few hundred characters) in the URL hash.
When views are saved, links carry them too (``w=``), and *Copy presentation
link* opens presenting them (``p=1``).

**Modes.** *Focus* (the default) shows the figure, its key and one quiet bar
that fades while the pointer rests. *Detailed* keeps the layers panel, the
inspector and the full transport in view. Choose with
``make_plot(viewer_mode=...)`` or ``?mode=detailed``.

**Widgets and actions.** The widgets button opens the *Birth tree* and
*Relative SFH* panels; they are saved with views. Figures made with
``make_plot(actions=...)`` show an action bar of scripted camera and time
moves.

**Annotations.** A click places what the tool bar draws: on a cluster it rides
along with the cluster's orbit, on a dust map it lands in the dust, elsewhere
on the plane through the orbit centre (Alt places freely). Selected
annotations show handles: curve points (a "+" between two bends the curve),
a shape's centre, size and per-axis size, a ↻ handle that turns it like a
ball (Shift spins it in the view), a label's size. The style panel sets
colour, opacity, line, arrowheads, look (bubble, shell or wire; box or
edges), rotation, position in pc and *Present day only*. A shape can select
what it holds, and a curve what lies within its reach: *Highlight* colours
those objects like the annotation, *Isolate* shows only them, and both follow
the objects through time (Sky member stars too). What you draw groups itself in the
key: a label put on a shape names it, and a run of shapes of one kind and
colour is one entry, which toggles, solos and renames like a layer.
Annotations are part of the figure: views capture them (and morph them in
transitions), links carry them, and saving writes them into the file.
Authors can add them from Python with ``make_plot(annotations=...)`` (see
:mod:`oviz.annotations`).

**KT maps and flow lines.** A kinetic tomography map (gas density with its
line-of-sight velocity) is a volume whose opacity follows the density and
whose colour shows a velocity or the density: *Colour by* in its row of the
layers panel switches between the fields it carries (the measured velocity,
the residual after subtracting Galactic rotation) and density, each with its
own colormap and colour bar. Flow layers are animated streamlines, light
pulses running along each line at the gas's own speed. A flow's row sets its
colour (solid, or by its value through a colormap and range), opacity, width,
pulse speed, spacing and trail, and how much of each line shows between
pulses; *Pause flow* in More stops them all (Space does too when the figure
has no timeline). A KT map only measures motion along the line of sight, so
its flow lines run along sight lines: pulses leave the Sun where the gas
recedes and come towards it where it approaches. Views capture all of this.
Authors build them with :mod:`oviz.kt` (or :mod:`oviz.viewer.flow` for any
3D velocity field).

**Trace options for authors.** Set them with the trace's ``meta``:

- ``{"oviz_role": "guide"}``: an annotation (labels, a length bar, a model
  curve) with its own switch under *Guides*, not a row of the key.
- ``{"oviz_pickable": False}``: drawn, but never hovered, clicked, lassoed or
  searched.
- ``{"oviz_hide_in_sky": True}``: left out of Sky view and its key, like the
  Sun and spiral-arm traces.

``make_plot(show_sun=True)`` (the default) adds the Sun when the data have no
"Sun" trace. ``make_plot(spiral_arm_models=...)`` adds published spiral arms
(see :mod:`oviz.spiral_models`), hidden until switched on.


Upgrading existing figures
--------------------------

Figures written by earlier Oviz releases carry their full scene, so they
convert without re-running the analysis; saved States migrate too.

.. code-block:: bash

   python -m oviz.viewer.upgrade old_figure.html new_figure.html [--mode detailed] [--camera-anchor sun]

.. code-block:: python

   import oviz
   oviz.upgrade_html("old_figure.html", "new_figure.html")


AR on iPhone and iPad
---------------------

**View in AR** opens the figure in Apple's AR Quick Look as a tabletop
time-lapse: visible objects move along their tracks, visible dust volumes
become see-through image slices that appear at the present day, and a base
plate carries distance rings and a time readout. *View this moment in AR*
gives a still of the current time. The Share menu saves the same USDZ.

To ship a prebuilt model next to a published page, pass
``OvizFigure(..., ar_model="figure.usdz")`` and save the file from the Share
menu (or ``window.Oviz.viewer.arModel()``). Serve ``.usdz`` as
``model/vnd.usdz+zip``; check it with ``usdchecker --arkit``.


Browser API
-----------

``window.Oviz.viewer`` (or ``window.Oviz.get(rootId)``) exposes:

``setTime(t)``, ``play()``, ``pause()``, ``time``
    Timeline control.
``setViewMode("3d" | "sky")``
    Fly between Galactic 3D and Sky.
``cameraAnchor``, ``setCameraAnchor(anchor)``
    ``"lsr"``, ``"sun"``, ``"free"``, or ``{trace, index}`` for an object.
``padding``, ``setPadding({top, right, bottom, left}, {duration})``
    The part of the window a host page covers, in CSS px: the scene centres
    in the rest (an off-axis projection; the pose, States and Sky
    registration are unchanged) and the controls lay out inside it.
``screenshot({scale})``
    A PNG ``Blob`` of the WebGL layer.
``arModel({moment})``, ``viewInAr({moment})``
    The AR model as ``{blob, summary}``, and the Quick Look hand-off.
``viewLink({views, present})``, ``presentationLink()``
    Promises of shareable links.
``getState()``, ``applyState(state, {instant, duration_ms, easing, keepCamera})``
    Capture the whole viewer, and restore a State exactly (animated unless
    ``instant``; the promise resolves on arrival).
``states``
    ``list()``, ``goTo(indexOrId)``, ``next()``, ``previous()``, ``add()``,
    ``capture()``, ``present(on)``, ``exportHtml({presentOnly, currentOnly,
    download})`` (``download: false`` returns the HTML text). ``current()``
    is the view you are on (1-based, 0 for none): words written and drawings
    made go into it. ``leave()`` leaves it (Esc), taking its words, drawings
    and plots off the figure; ``updateCurrent()`` gives it the camera, time
    and layers you see (Shift+N). On a view, ``add()`` makes the next view
    without them, except boxes kept on new views.
``slides``
    The figure's slide deck (see :mod:`oviz.slides`): ``list()``,
    ``current()``, ``goTo(n | id, step)``, ``next()``, ``previous()``,
    ``start(n)``, ``stop()``, ``edit(on)``, ``overview(on)``,
    ``presenter(on)`` (the presenter view, a second window; it opens only
    from a key press or click), ``undo()``, ``redo()``, ``deck()`` and
    ``setDeck(json)``. The root element fires ``oviz:slide`` events with
    ``{index, step, id}``.
``text``
    Titles, captions and notes over the figure (text mode, Shift+T), saved
    with each view: ``doc()``, ``setDoc(json)``, ``edit(on)``,
    ``add(preset, fields)`` (``"title"``, ``"body"`` or ``"caption"``;
    returns the new id), ``remove(id)``, ``select(id)`` and ``active``. A
    document's ``fade`` (0…0.9) dims the scene behind the view's words; a
    box with ``keep: true`` carries into new views made from its view.
``setStage({top, right, bottom, left})``
    A view's stage (fractions of the window that its plots cover): the scene
    centres in the rest. Saved views keep it (``ext.stage``).

Plots that are not 3D space (:class:`oviz.slides.PlotWidgets`, ``manifest.plots``)
open as widgets from the Widgets menu. Each follows the scene's time, has a
⚙ menu for its look, and can steer the scene: selecting a time range
(Shift-drag) dims the clusters not born then or shows exactly those
supernovae, depending on its ``link``. Saved views remember which plots are
open, where, and how they look.
``stats()``
    Frame and volume timings.

Embedding pages can drive a figure in an iframe with ``postMessage``
(``{type: "oviz", command, args}``; commands ``goTo``, ``original``,
``next``, ``previous``, ``present``, ``setTime``, ``play``, ``pause``,
``setViewMode``, ``setPadding``) and listen for ``oviz:transition-start``
and ``oviz:transition-end`` events. The frame posts ``{type: "oviz:ready"}``
to its parent once it listens, and ``{type: "oviz:state", index, id}``
whenever a saved view starts to apply (``id`` is ``"original"`` for the
opening view).

A figure made to sit under a page's text (a background) is written with
``OvizFigure(..., embed=True)`` or loaded with ``?embed=1``: it shows no
title or search button, and its key lists only the layers in view. A page
whose text covers part of the figure passes the covered CSS px as
``?padding=top,right,bottom,left`` (so the first frame is already centred)
and keeps it current with ``setPadding`` as its layout changes.


How it works (for maintainers)
------------------------------

**Bundle.** :func:`oviz.viewer.compile_scene_spec` turns the scene spec into a
JSON manifest plus binary blobs. Positions over time are ``(frames, objects,
3)`` float32, collapsed when static or rigidly moving; per-object attributes
are stored once; volumes keep uint8 voxels plus a block-max occupancy grid
(event-density volumes keep their events and are rebuilt in the browser);
member stars become position and tangential-velocity columns. Blobs are
byte-shuffled, gzipped and base64-encoded, and decode in priority order so
traces draw before volumes arrive. The July 25 figure is 24 MB (48 MB
classic) and draws its first frame in about 70 ms.

**Engine.** Plain WebGL2: one instanced draw per trace; frame positions read
from a float texture and spline-interpolated in the vertex shader; the star
PSF as one premultiplied halo + core pass; ray-marched volumes at half
resolution while moving and cached when still; GPU picking on each point's
core; demand-driven rendering (while only flow pulses move, the rest of the
scene is reused from a cached frame); full recovery after a lost WebGL
context.

**Source layout.** ``oviz/viewer/web/src`` holds ES modules that also run in
Node for tests (``node --test tests/viewer_js/*.test.mjs``).
:mod:`oviz.viewer.build` bundles them into one script; each module keeps its
own scope and exported names must be unique. ``styles/`` holds the design
system (tokens in ``00-tokens.css``) and ``template.html`` the page skeleton,
mirrored by ``src/app/export.js``.

- ``core/``: maths, colour, bundle loader, events.
- ``engine/``: GL helpers, camera, anchors, controls, renderer, frame textures.
- ``layers/``: points, lines, labels, image planes, volumes, KDE volumes,
  annotations, flow lines.
- ``sky/``: Aladin, survey catalogue, layer stack, picker, lens, SIMBAD,
  member stars.
- ``app/``: viewer, timeline, state model, States, links, drafts, export, API.
- ``ui/``: shell, layers panel, dock, inspector, palette, story, filter,
  lasso, recorder, widget host and widgets, actions, axes, annotate
  (``annotate-model.js`` holds its DOM-free model), flow.

Per-object GPU state is a bitfield: 1 dimmed and 2 hidden by the filter, 4
replaced by member stars in Sky view, 8 dimmed and 16 hidden by a lasso (for
CPU readers; the shaders draw the lasso from a separate per-object pair so
selections can crossfade), 32 dimmed by the Birth tree, 64 hidden outside an
isolating annotation. Annotation highlights travel in a per-object colour.
