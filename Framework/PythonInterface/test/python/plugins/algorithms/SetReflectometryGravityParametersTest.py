# Mantid Repository : https://github.com/mantidproject/mantid
#
# Copyright &copy; 2026 ISIS Rutherford Appleton Laboratory UKRI,
#   NScD Oak Ridge National Laboratory, European Spallation Source,
#   Institut Laue - Langevin & CSNS, Institute of High Energy Physics, CAS
#   SPDX - License - Identifier: GPL - 3.0 +
import math
import unittest

import numpy as np
from mantid.kernel import FloatTimeSeriesProperty
from mantid.simpleapi import (
    AddSampleLog,
    ConvertToMD,
    ConvertToMDMinMaxLocal,
    CreateWorkspace,
    DeleteLog,
    DeleteWorkspace,
    LoadEmptyInstrument,
    LoadInstrument,
    SetGoniometer,
    SetReflectometryGravityParameters,
    mtd,
)


def add_log(ws, name, text, log_type="Number Series"):
    AddSampleLog(Workspace=ws, LogName=name, LogText=text, LogType=log_type)


class SetReflectometryGravityParametersTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ref_l = LoadEmptyInstrument(InstrumentName="REF_L", OutputWorkspace="__ref_l_empty")

    @classmethod
    def tearDownClass(cls):
        DeleteWorkspace(cls.ref_l)

    def setUp(self):
        self.ws = self.ref_l.clone(OutputWorkspace="__ref_l")
        add_log(self.ws, "BL4B:Mot:thi.RBV", "2.0")
        add_log(self.ws, "BL4B:CS:Mode:Coordinates", "0")
        add_log(self.ws, "BL4B:Mot:ths.RBV", "1.0")

    def tearDown(self):
        if mtd.doesExist("__ref_l"):
            DeleteWorkspace("__ref_l")

    def logs(self):
        run = self.ws.run()
        return {name: run.getProperty(name).value for name in run.keys() if name.startswith("gravity_")}

    def test_ref_l_defaults(self):
        SetReflectometryGravityParameters(Workspace=self.ws)
        logs = self.logs()
        # xi-reference 445 mm minus the default xi of 310 mm, and s1-sample-distance from the parameter file
        self.assertAlmostEqual(logs["gravity_slit_near_distance"], 0.135, places=12)
        self.assertAlmostEqual(logs["gravity_slit_far_distance"], 1.485, places=12)
        # earth-centred, reflection up: the beam descends at thi
        self.assertAlmostEqual(logs["gravity_beam_elevation"], -math.radians(2.0), places=12)
        # the horizontal sample's normal is true vertical, tilted in the lab frame by the elevation
        normal = [float(v) for v in logs["gravity_surface_normal"].split(",")]
        for value, expected in zip(normal, [0.0, math.cos(math.radians(2.0)), -math.sin(math.radians(2.0))]):
            self.assertAlmostEqual(value, expected, places=15)
        self.assertEqual(
            sorted(logs), ["gravity_beam_elevation", "gravity_slit_far_distance", "gravity_slit_near_distance", "gravity_surface_normal"]
        )

    def test_surface_normal_is_in_the_sample_frame(self):
        SetGoniometer(Workspace=self.ws, Axis0="-2.0,1,0,0,1")
        SetReflectometryGravityParameters(Workspace=self.ws)
        # the goniometer tilts the sample by the beam elevation, so true vertical is sample y
        normal = [float(v) for v in self.logs()["gravity_surface_normal"].split(",")]
        for value, expected in zip(normal, [0.0, 1.0, 0.0]):
            self.assertAlmostEqual(value, expected, places=15)

    def test_xi_log_sets_the_near_slit(self):
        xi = FloatTimeSeriesProperty("BL4B:Mot:xi.RBV")
        xi.addValue("2026-01-01T00:00:00", 300.0)
        xi.addValue("2026-01-01T00:01:00", 320.0)
        self.ws.mutableRun().addProperty("BL4B:Mot:xi.RBV", xi, True)
        SetReflectometryGravityParameters(Workspace=self.ws)
        # the last value of a series is used
        self.assertAlmostEqual(self.logs()["gravity_slit_near_distance"], 0.125, places=12)

    def test_beam_centred_geometry_subtracts_the_optics_incline(self):
        add_log(self.ws, "BL4B:Mot:thi.RBV", "42.0")
        add_log(self.ws, "BL4B:CS:Mode:Coordinates", "1")
        SetReflectometryGravityParameters(Workspace=self.ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(38.0), places=12)

    def test_beam_centred_geometry_uses_the_offset_log(self):
        add_log(self.ws, "BL4B:Mot:thi.RBV", "42.0")
        add_log(self.ws, "BL4B:CS:Mode:Coordinates", "1")
        add_log(self.ws, "BL4B:CS:BeamToEarthCenterAngleOffset", "3.5")
        SetReflectometryGravityParameters(Workspace=self.ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(38.5), places=12)
        # the offset is ignored in earth-centred geometry
        add_log(self.ws, "BL4B:CS:Mode:Coordinates", "0")
        SetReflectometryGravityParameters(Workspace=self.ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(42.0), places=12)

    def test_operating_mode_fallback(self):
        ws = self.ref_l.clone(OutputWorkspace="__ref_l")
        self.ws = ws
        add_log(ws, "BL4B:Mot:thi.RBV", "42.0")
        add_log(ws, "BL4B:Mot:ths.RBV", "0.0")
        SetReflectometryGravityParameters(Workspace=ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(38.0), places=12)
        add_log(ws, "BL4B:CS:ExpPl:OperatingMode", "Free Liquid", log_type="String")
        SetReflectometryGravityParameters(Workspace=ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(42.0), places=12)

    def test_reflection_direction(self):
        add_log(self.ws, "BL4B:Mot:ths.RBV", "-1.0")
        SetReflectometryGravityParameters(Workspace=self.ws)
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], math.radians(2.0), places=12)
        SetReflectometryGravityParameters(Workspace=self.ws, ReflectionDirection="Up")
        self.assertAlmostEqual(self.logs()["gravity_beam_elevation"], -math.radians(2.0), places=12)

    def test_missing_logs_raise(self):
        DeleteLog(Workspace=self.ws, Name="BL4B:Mot:ths.RBV")
        with self.assertRaisesRegex(RuntimeError, "ReflectionDirection"):
            SetReflectometryGravityParameters(Workspace=self.ws)
        # an explicit direction needs no ths
        SetReflectometryGravityParameters(Workspace=self.ws, ReflectionDirection="Down")
        DeleteLog(Workspace=self.ws, Name="BL4B:Mot:thi.RBV")
        with self.assertRaisesRegex(RuntimeError, "thi"):
            SetReflectometryGravityParameters(Workspace=self.ws, ReflectionDirection="Down")

    def test_other_instruments_are_refused(self):
        for instrument in ("REF_M", "INTER"):
            ws = LoadEmptyInstrument(InstrumentName=instrument, OutputWorkspace="__other")
            with self.assertRaisesRegex(RuntimeError, "REF_L only"):
                SetReflectometryGravityParameters(Workspace=ws)
            DeleteWorkspace(ws)

    def test_convert_to_md_with_ref_l_geometry(self):
        """Gravity lowers the vertical Q component on both legs; a few REF_L pixels, events at 2-17 A."""
        detector_ids = [self.ref_l.getSpectrum(i).getDetectorIDs()[0] for i in range(40000, 77824, 3800)]
        tof = np.linspace(20000.0, 160000.0, 51)
        ws = CreateWorkspace(
            DataX=np.tile(tof, len(detector_ids)),
            DataY=np.ones(50 * len(detector_ids)),
            NSpec=len(detector_ids),
            UnitX="TOF",
            OutputWorkspace="__ref_l",
        )
        LoadInstrument(Workspace=ws, InstrumentName="REF_L", RewriteSpectraMap=False)
        for i, detector_id in enumerate(detector_ids):
            ws.getSpectrum(i).setDetectorID(detector_id)
        add_log(ws, "BL4B:Mot:thi.RBV", "0.64")
        add_log(ws, "BL4B:CS:Mode:Coordinates", "0")
        add_log(ws, "BL4B:Mot:ths.RBV", "0.0")
        SetReflectometryGravityParameters(Workspace=ws)

        common = dict(InputWorkspace=ws, dEAnalysisMode="Elastic", Q3DFrames="Q_lab", MinValues="-1,-1,-1", MaxValues="1,1,1")
        plain = ConvertToMD(QDimensions="Q3D", OutputWorkspace="__md_plain", **common)
        gravity = ConvertToMD(QDimensions="Q3DGravity", OutputWorkspace="__md_gravity", **common)
        self.assertEqual(plain.getNEvents(), gravity.getNEvents())
        self.assertGreater(gravity.getNEvents(), 0)

        # the vertical (lab y) Q component spans a range shifted down by gravity
        ranges = {
            mode: ConvertToMDMinMaxLocal(InputWorkspace=ws, QDimensions=mode, dEAnalysisMode="Elastic", Q3DFrames="Q_lab")
            for mode in ("Q3D", "Q3DGravity")
        }
        for limit in (0, 1):  # MinValues, MaxValues
            shift = ranges["Q3DGravity"][limit][1] - ranges["Q3D"][limit][1]
            self.assertLess(shift, 0.0)
            self.assertLess(abs(shift), 1e-3)
        DeleteWorkspace(plain)
        DeleteWorkspace(gravity)


if __name__ == "__main__":
    unittest.main()
