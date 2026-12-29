.. _xref-pynastran_gui_headless:

=======================================
Headless GUI (Offscreen Batch Plotting)
=======================================

``pyNastranGUI_headless`` (also runnable as ``python -m pyNastran.gui.headless``)
renders screenshots, tiled figures, animations (``.gif``, ``.mp4``, ``.webm``),
and JSON numerical queries without opening a window. It runs the real
``MainWindow`` on Qt's ``offscreen`` platform, so geometry, results, legends,
clips, and overlays match the interactive GUI.

Command Line
============

Quick single-case views and case listing::

    pyNastranGUI_headless model.bdf -o geom.png --view=iso,+z,-y
    pyNastranGUI_headless model.bdf model.op2 --list_cases
    pyNastranGUI_headless model.bdf model.op2 --case "von Mises; Subcase 1" --size 1600 1000

Batch recipes and watching for updated OP2 files::

    pyNastranGUI_headless --recipe report.json
    pyNastranGUI_headless rev_b.bdf rev_b.op2 --recipe report.json --output_dir rev_b
    pyNastranGUI_headless --recipe report.json --watch

Start from the Interactive GUI
==============================

To avoid hand-writing camera coordinates and legend settings, set up a view in
``pyNastranGUI`` and choose **File -> Export Headless Recipe...** (or call
``pyNastran.gui.headless_recipe.export_recipe(gui, 'report.json')``). The
exported JSON captures the loaded files, window size, camera, active result and
legend settings, visible group, display options, and clipping, and can be run
directly with ``pyNastranGUI_headless --recipe report.json``.

JSON Recipes
============

A recipe defines reusable ``groups``, derived ``cases`` (envelopes, calculator
expressions, and two-run differences), image/animation ``shots``, and numerical
``queries``. Paths are resolved relative to the recipe file's directory.

.. code-block:: json

    {
      "input": "model.bdf",
      "results": "model.op2",
      "results_b": "rev_b.op2",
      "custom_results": [
        {"filename": "allowables.csv", "location": "centroid"}
      ],
      "size": [1600, 1000],
      "output_dir": "pictures",
      "groups": {
        "skin": {"property_ids": [10, 11]},
        "hotspot": {"element_ids": "100:110,120"},
        "alum_shells": {"material_ids": [1], "element_types": ["CQUAD4", "CTRIA3"]},
        "upper_skin": {"group": "skin", "clip": ["z>0"]},
        "skin_only": {"subtract": ["skin", "hotspot"]}
      },
      "cases": {
        "vm_env": {
          "envelope": "absmax",
          "cases": "von Mises; Plate Stress"
        },
        "ms": {
          "calc": "allow / (1.5 * vm) - 1",
          "title": "Margin of Safety",
          "variables": {
            "allow": "allowable",
            "vm": "von Mises; Subcase 1"
          }
        },
        "dz": {
          "diff": "Displacement T_XYZ; Subcase 1",
          "relative": false
        }
      },
      "defaults": {
        "views": ["iso"],
        "colormap": "jet",
        "lighting": "auto"
      },
      "shots": [
        {"output": "geom.png", "icase": null, "views": ["iso", "+z"]},
        {"output": "vm_skin.png", "icase": "vm_env", "groups": ["skin"], "show_min_max": true},
        {"output": "vm_gov.png", "icase": "vm_env:controlling"},
        {
          "output": "ply1.png",
          "icase": "Stress 11; Composite",
          "result_options": {"layers": [1, 2], "derivation": "Max"}
        },
        {
          "output": "vm_thresh.png",
          "icase": "vm_env",
          "threshold_min": 30000.0,
          "nan_opacity": 0.15,
          "nan_color": [0.85, 0.85, 0.85]
        },
        {"output": "modes.png", "cases": "Eigenvector", "title": "{legend}; {label}"},
        {
          "output": "mode1.mp4",
          "icase": "Eigenvector; Mode 1",
          "animation": {"time": 2.0, "fps": 24}
        },
        {
          "output": "orbit.gif",
          "icase": "vm_env",
          "animation": {"type": "turntable", "axis": "z", "angle": 360.0, "time": 3.0, "fps": 15}
        },
        {
          "output": "compare.png",
          "tiles": [
            {"icase": "vm_env", "title": "Envelope"},
            {"icase": "dz", "title": "Rev B - Rev A"}
          ],
          "ncols": 2
        }
      ],
      "queries": [
        {"output": "probe.json", "probe": {"icase": "vm_env", "group": "hotspot"}},
        {"output": "stats.json", "stats": {"icase": "ms", "group": "skin", "clip": ["y>0"]}},
        {"output": "governs.json", "envelope_summary": {"envelope": "vm_env"}},
        {"output": "cases.json", "list_cases": {"contains": "Stress"}}
      ]
    }

Groups, Thresholding, and Upfront Validation
============================================

- **Richer groups**: top-level ``groups`` entries support ``element_ids``,
  ``property_ids``, ``material_ids``, ``element_types``, ``set_ids`` (BDF
  ``SET1``/``SET3``), spatial filters (``bbox`` and ``clip``), and boolean
  operations (``group``, ``union``, ``intersect``, ``subtract``, ``invert``).
- **Threshold plotting**: pass ``threshold_min`` / ``threshold_max`` on any
  fringe shot to mask out-of-range values to NaN, styled with ``nan_color``
  and ``nan_opacity`` (``0.0`` hides masked elements/nodes; ``0.15`` ghosts
  them). ``export_recipe`` captures active threshold and NaN settings.
- **Physical scale bar**: pass ``scale_bar=True`` and optional
  ``scale_bar_units="in"`` on any shot (also captured by ``export_recipe``).
- **Standalone 3D export**: pass ``export_3d_filename`` (``.html``, ``.glb``,
  ``.gltf``, ``.vtp``, or ``.vtu``) on any shot, or call
  ``pyNastran.gui.headless.export_3d(gui, filename)`` directly, to export the
  visible, deformed, clipped mesh with active fringe colors and legend.
- **Section cuts and path probes**:
  - Shots accept ``section_cuts`` (3D cutting plane / station / load-arrow
    overlays) and ``path_probes`` (2D plane-cut, 3D surface geodesic, or 3D
    projected surface path overlays with optional CSV and PNG plots).
  - Queries support ``section_cut_loads`` (GPFORCE / Shear-Moment-Torque
    sweeps and single-station interface loads), ``section_cut_result``
    (edge/face scalar cutting-plane slices), and ``path_probe`` (nodal or
    centroidal fringe sampling along curved surfaces). Relative
    ``csv_filename`` and ``plot_filename`` paths are resolved against
    ``output_dir``.
- **Automatic upfront validation**: ``run_recipe`` validates static recipe
  schema and input file paths before loading the model, and validates every
  shot, tile, animation, and query against the loaded cases and actors before
  rendering shot 0 or writing any output file.

Animations (.gif, .mp4, .webm)
==============================

Pass ``animation`` in ``save_views`` or a recipe shot:

- **Displacement / time / phase**: omit ``type`` (or set ``scale``, ``phase``,
  ``time``) with ``icase_disp`` or a displacement ``icase``.
- **Scene animations (no displacement required)**:
  - ``type: "turntable"`` (alias ``"orbit"``): orbits the camera around its
    focal point (``axis``, ``angle``, ``direction``).
  - ``type: "clip"`` (alias ``"clip_sweep"``): sweeps a clipping plane across
    the model (``axis``, ``start``, ``end``, ``keep``, ``clip_mode``,
    ``show_clip_outlines``, ``round_trip``).
  - ``type: "explode"`` (alias ``"explode_sweep"``): sweeps exploded group
    pieces apart (``by``, ``factor``, ``axis``, ``labels``, ``max_groups``,
    ``round_trip``).
- ``.gif`` uses ``imageio`` (supports ``nrepeat`` looping).
- ``.mp4`` (default codec ``libx264``) and ``.webm`` (default codec
  ``libvpx-vp9``) use ``imageio-ffmpeg`` (``pip install imageio-ffmpeg``) or
  ``ffmpeg`` on ``PATH``. Odd frame dimensions are padded automatically to even
  pixels for YUV420 encoding.
- Any other output extension (for example ``.png``) defaults to ``.gif``.

Python API
==========

Load once and generate as many views, derived cases, or queries as needed:

.. code-block:: python

    from pyNastran.gui.headless import create_headless_gui, load_model, save_views
    from pyNastran.gui.headless_cases import find_case, case_stats
    from pyNastran.gui.headless_recipe import run_recipe, export_recipe

    gui = create_headless_gui(1600, 1000)
    load_model(gui, 'model.bdf', 'model.op2')

    icase = find_case(gui, 'von Mises; Subcase 1')
    save_views(gui, 'vm.png', views=['iso', '+z'], icase=icase, show_min_max=True)
    stats = case_stats(gui, icase, property_ids=[10, 11])

    # Run a recipe against an already-loaded GUI without reloading the model
    run_recipe('report.json', gui=gui, load=False)
