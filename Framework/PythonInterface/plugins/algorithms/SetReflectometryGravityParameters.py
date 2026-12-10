# Mantid Repository : https://github.com/mantidproject/mantid
#
# Copyright &copy; 2026 ISIS Rutherford Appleton Laboratory UKRI,
#   NScD Oak Ridge National Laboratory, European Spallation Source,
#   Institut Laue - Langevin & CSNS, Institute of High Energy Physics, CAS
#   SPDX - License - Identifier: GPL - 3.0 +
import math

import numpy as np

from mantid.api import AlgorithmFactory, MatrixWorkspaceProperty, PythonAlgorithm
from mantid.kernel import Direction, StringListValidator

# REF_L (LIQREF, BL-4B) logs and defaults
XI_LOG = "BL4B:Mot:xi.RBV"
THI_LOG = "BL4B:Mot:thi.RBV"
THS_LOG = "BL4B:Mot:ths.RBV"
COORDINATES_LOG = "BL4B:CS:Mode:Coordinates"
OPERATING_MODE_LOG = "BL4B:CS:ExpPl:OperatingMode"
BEAM_OFFSET_LOG = "BL4B:CS:BeamToEarthCenterAngleOffset"
DEFAULT_XI = 310.0  # mm
DEFAULT_XI_REFERENCE = 445.0  # mm, xi reading with the Si slit at the sample
DEFAULT_S1_SAMPLE_DISTANCE = 1.485  # m
DEFAULT_BEAM_OFFSET = 4.0  # degrees, incline of the beamline optics, for runs without the offset log
REFLECT_UP_THRESHOLD = -0.001  # ths at or above this value means the beam comes down onto the sample


class SetReflectometryGravityParameters(PythonAlgorithm):
    def category(self):
        return "Reflectometry\\SNS"

    def seeAlso(self):
        return ["ConvertToMD"]

    def name(self):
        return "SetReflectometryGravityParameters"

    def version(self):
        return 1

    def summary(self):
        return "Add the gravity_* sample logs that ConvertToMD needs for QDimensions=Q3DGravity, from the instrument's own logs."

    def PyInit(self):
        self.declareProperty(
            MatrixWorkspaceProperty("Workspace", "", direction=Direction.InOut),
            doc="Workspace to add the gravity_* logs to. Supported instrument: REF_L.",
        )
        self.declareProperty(
            "ReflectionDirection",
            "Auto",
            StringListValidator(["Auto", "Up", "Down"]),
            doc="Up: the beam comes down onto the sample. Down: it comes up from below. "
            f"Auto: Up when {THS_LOG} >= {REFLECT_UP_THRESHOLD}, else Down. Set it explicitly for a direct beam, "
            "to the direction of its reflected run.",
        )

    def validateInputs(self):
        issues = {}
        ws = self.getProperty("Workspace").value
        if ws is None:
            return issues
        instrument = ws.getInstrument().getName()
        if instrument != "REF_L":
            issues["Workspace"] = f"Gravity parameters are known for REF_L only, not '{instrument}'. Add the gravity_* logs directly."
        return issues

    def PyExec(self):
        ws = self.getProperty("Workspace").value
        run = ws.run()
        instrument = ws.getInstrument()

        xi_reference = self._instrument_parameter(instrument, "xi-reference", DEFAULT_XI_REFERENCE)
        s1_sample_distance = self._instrument_parameter(instrument, "s1-sample-distance", DEFAULT_S1_SAMPLE_DISTANCE)
        if XI_LOG in run:
            xi = self._last_value(run, XI_LOG)
        else:
            xi = DEFAULT_XI
            self.log().warning(f"{XI_LOG} not found: using xi = {DEFAULT_XI} mm")
        near_slit = (xi_reference - xi) / 1000.0
        far_slit = s1_sample_distance

        if THI_LOG not in run:
            raise RuntimeError(f"{THI_LOG} is needed to find the incident beam angle")
        thi = self._last_value(run, THI_LOG)
        if self._is_earth_centred(run):
            theta_in = abs(thi)
        else:
            if BEAM_OFFSET_LOG in run:
                offset = self._last_value(run, BEAM_OFFSET_LOG)
            else:
                offset = DEFAULT_BEAM_OFFSET
                self.log().warning(f"{BEAM_OFFSET_LOG} not found: using the {DEFAULT_BEAM_OFFSET} deg optics incline")
            theta_in = abs(thi - offset)

        direction = self.getProperty("ReflectionDirection").value
        if direction == "Auto":
            if THS_LOG not in run:
                raise RuntimeError(f"{THS_LOG} is needed to find the reflection direction; set ReflectionDirection to Up or Down")
            direction = "Up" if self._last_value(run, THS_LOG) >= REFLECT_UP_THRESHOLD else "Down"
        # reflection up: the incident beam descends, so its elevation is negative
        elevation = math.radians(-theta_in if direction == "Up" else theta_in)

        self.log().information(
            f"Gravity parameters: near slit {near_slit:.4f} m, far slit {far_slit:.4f} m, "
            f"beam elevation {math.degrees(elevation):.4f} deg (reflection {direction.lower()})"
        )
        run.addProperty("gravity_slit_near_distance", float(near_slit), "m", True)
        run.addProperty("gravity_slit_far_distance", float(far_slit), "m", True)
        run.addProperty("gravity_beam_elevation", float(elevation), "rad", True)
        # the sample is horizontal: its normal is true vertical, which the beam elevation tilts in the
        # lab frame, written in the sample frame for ConvertToMD to rotate back with the goniometer
        up = np.array([0.0, math.cos(elevation), math.sin(elevation)])
        normal = run.getGoniometer().getR().T @ up
        run.addProperty("gravity_surface_normal", ",".join(repr(float(v)) for v in normal), True)
        self.setProperty("Workspace", ws)

    def _instrument_parameter(self, instrument, name, default):
        if instrument.hasParameter(name):
            return instrument.getNumberParameter(name)[0]
        self.log().warning(f"Instrument parameter {name} not found: using {default}")
        return default

    @staticmethod
    def _last_value(run, name):
        """The last value of a log series (earlier entries can predate the run), or a single value."""
        value = run.getProperty(name).value
        if hasattr(value, "__len__") and not isinstance(value, str):
            return value[-1]
        return value

    def _is_earth_centred(self, run):
        if COORDINATES_LOG in run:
            try:
                return int(self._last_value(run, COORDINATES_LOG)) == 0
            except TypeError, ValueError:
                return False
        return OPERATING_MODE_LOG in run and self._last_value(run, OPERATING_MODE_LOG) == "Free Liquid"


AlgorithmFactory.subscribe(SetReflectometryGravityParameters)
