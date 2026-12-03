"""Kratos process: human-readable log of the flag-tip displacement, for watching
whether a case starts to oscillate (and cancelling it once it does).

Writes CSM/../tip_displacement.log (the case directory), one line every
`interval` seconds of simulated time:

    time [s] | u_x [mm] | u_y [mm] | amp_1s [mm] | amp/D | trend | note

  u_x, u_y   displacement of the node nearest the tip point A = (0.6, 0.2)
  amp_1s     half the peak-to-peak u_y over the last 1 s (oscillation amplitude)
  amp/D      the same, over the cylinder diameter D = 0.1 m
  trend      amp_1s now / amp_1s 1 s ago (> 1 growing, < 1 decaying)
  note       'kick ramp' while the 1 mm kick is imposed (t <= 4 s),
             'released' on the first line after it,
             'OSCILLATING' on every line where amp_1s > `flag_mm` after the release.

Restart-safe: on start it drops any lines beyond the restart time and keeps
appending.  Added to ProjectParameters.json by make_cases.py.
"""
import collections
import os

import KratosMultiphysics as KM


def Factory(settings, model):
    return TipMonitorProcess(model, settings["Parameters"])


class TipMonitorProcess(KM.Process):
    def __init__(self, model, params):
        KM.Process.__init__(self)
        default = KM.Parameters('''{
            "model_part_name" : "Structure",
            "tip_point"       : [0.6, 0.2, 0.0],
            "interval"        : 0.01,
            "release_time"    : 4.0,
            "flag_mm"         : 5.0,
            "file"            : "../tip_displacement.log"
        }''')
        params.ValidateAndAssignDefaults(default)
        self.mp = model[params["model_part_name"].GetString()]
        self.tp = [params["tip_point"][i].GetDouble() for i in range(3)]
        self.interval = params["interval"].GetDouble()
        self.t_rel = params["release_time"].GetDouble()
        self.flag = params["flag_mm"].GetDouble()
        self.path = params["file"].GetString()
        self.node = None
        self.hist = collections.deque()          # (t, u_y) over the last 2 s
        self.next_t = None
        self.flag_time = None
        self.release_logged = False

    def ExecuteInitialize(self):
        x, y = self.tp[0], self.tp[1]
        self.node = min(self.mp.Nodes, key=lambda n: (n.X0 - x) ** 2 + (n.Y0 - y) ** 2)
        t0 = self.mp.ProcessInfo[KM.TIME]
        keep = []
        if os.path.exists(self.path):                     # restart: trim the future
            for ln in open(self.path):
                s = ln.split("|")[0].strip()
                try:
                    if float(s) > t0 + 1e-9:
                        continue
                    if "OSCILLATING" in ln and self.flag_time is None:
                        self.flag_time = float(s)
                    if "released" in ln:
                        self.release_logged = True
                except ValueError:
                    pass
                keep.append(ln)
        if not keep:
            keep = [
                "# Flag-tip displacement, point A = (%.3f, %.3f) m, node %d\n"
                % (x, y, self.node.Id),
                "# kick: 1 mm imposed on a raised cosine until t = %.1f s, then released\n" % self.t_rel,
                "# OSCILLATING = oscillation amplitude over the last 1 s > %.1f mm after release\n" % self.flag,
                "#\n",
                "#  time [s] |  u_x [mm] |  u_y [mm] | amp_1s [mm] |  amp/D  | trend | note\n",
            ]
        with open(self.path, "w") as f:
            f.writelines(keep)
        self.next_t = t0 + self.interval

    def ExecuteFinalizeSolutionStep(self):
        t = self.mp.ProcessInfo[KM.TIME]
        uy = self.node.GetSolutionStepValue(KM.DISPLACEMENT_Y)
        self.hist.append((t, uy))
        while self.hist and self.hist[0][0] < t - 2.0:
            self.hist.popleft()
        if t + 1e-9 < self.next_t:
            return
        self.next_t += self.interval
        ux = self.node.GetSolutionStepValue(KM.DISPLACEMENT_X)
        last = [v for s, v in self.hist if s >= t - 1.0]
        prev = [v for s, v in self.hist if t - 2.0 <= s < t - 1.0]
        amp = 0.5 * (max(last) - min(last)) * 1e3 if last else 0.0
        amp0 = 0.5 * (max(prev) - min(prev)) * 1e3 if prev else 0.0
        trend = f"{amp / amp0:5.2f}" if amp0 > 1e-6 else "   - "
        note = ""
        if t <= self.t_rel:
            note = "kick ramp"
        elif not self.release_logged:
            note, self.release_logged = "released", True
        elif amp > self.flag:
            note = "OSCILLATING"
            if self.flag_time is None:
                self.flag_time = t
        with open(self.path, "a") as f:
            f.write(f"{t:10.3f} | {ux * 1e3:9.4f} | {uy * 1e3:9.4f} | {amp:11.4f} | "
                    f"{amp * 1e-3 / 0.1:7.4f} | {trend} | {note}\n")
