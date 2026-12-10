.. algorithm::

.. summary::

.. relatedalgorithms::

.. properties::

Description
-----------

This algorithm adds the ``gravity_*`` sample logs that :ref:`algm-ConvertToMD`
reads for ``QDimensions=Q3DGravity``. It works them out from the instrument's
own logs and parameters, so that the C++ transformation needs no
instrument-specific names. See :ref:`ReflectometryGravityCorrection` for the
physics.

Only REF_L (the SNS Liquids Reflectometer, BL-4B) is supported, with these
rules:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Log written
     - Source
   * - ``gravity_slit_near_distance``
     - ``xi-reference`` (instrument parameter, default 445 mm) minus the last value of
       ``BL4B:Mot:xi.RBV`` (default 310 mm, with a warning), in metres
   * - ``gravity_slit_far_distance``
     - ``s1-sample-distance`` (instrument parameter, default 1.485 m)
   * - ``gravity_beam_elevation``
     - Magnitude: the last value of ``BL4B:Mot:thi.RBV`` in earth-centred geometry, or that value
       minus the last value of ``BL4B:CS:BeamToEarthCenterAngleOffset`` in beam-centred geometry
       (4°, the incline of the beamline optics, with a warning for older runs without that log). The geometry is
       earth-centred when ``BL4B:CS:Mode:Coordinates`` is 0, or, without that log, when
       ``BL4B:CS:ExpPl:OperatingMode`` is ``Free Liquid``. Sign: negative (the beam descends) for
       reflection up, positive for reflection down.
   * - ``gravity_surface_normal``
     - True vertical, the normal of the horizontal sample, in the sample frame: :math:`(0, \cos\epsilon, \sin\epsilon)`
       for elevation :math:`\epsilon`, rotated back by the goniometer if one is set

With ``ReflectionDirection=Auto`` the direction is up when the last value of
``BL4B:Mot:ths.RBV`` is at least -0.001, and down otherwise. A direct beam
should be given the direction of its reflected run explicitly.

The algorithm raises an error when ``BL4B:Mot:thi.RBV`` is missing, or when
``BL4B:Mot:ths.RBV`` is missing and the direction is ``Auto``.

Other instruments, REF_M included, are refused; add the ``gravity_*`` logs to
their workspaces directly, with ``gravity_surface_normal`` set to the normal of
the sample surface, for example ``1,0,0`` for a vertical sample facing lab
:math:`x`.

The algorithm does not move the detector. The REF_L instrument definition
places the detector arm with no rotation, so the reduction must put the
detector at its true angle before :ref:`algm-ConvertToMD`.

Usage
-----

**Example: gravity parameters for an earth-centred REF_L run**

.. testcode:: ExSetReflectometryGravityParameters

   import math

   ws = LoadEmptyInstrument(InstrumentName="REF_L")
   AddSampleLog(ws, LogName="BL4B:Mot:thi.RBV", LogText="0.64", LogType="Number Series")
   AddSampleLog(ws, LogName="BL4B:CS:Mode:Coordinates", LogText="0", LogType="Number Series")
   AddSampleLog(ws, LogName="BL4B:Mot:ths.RBV", LogText="0.0", LogType="Number Series")
   SetReflectometryGravityParameters(Workspace=ws)

   run = ws.run()
   print(f"Near slit: {run['gravity_slit_near_distance'].value:.3f} m")
   print(f"Far slit: {run['gravity_slit_far_distance'].value:.3f} m")
   print(f"Beam elevation: {math.degrees(run['gravity_beam_elevation'].value):.2f} deg")

Output:

.. testoutput:: ExSetReflectometryGravityParameters

   Near slit: 0.135 m
   Far slit: 1.485 m
   Beam elevation: -0.64 deg

.. categories::

.. sourcelink::
