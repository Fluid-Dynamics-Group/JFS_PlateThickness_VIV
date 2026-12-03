import math

import KratosMultiphysics as KM


def Factory(settings, model):
    if not isinstance(settings, KM.Parameters):
        raise Exception("expected input shall be a Parameters object, encapsulating a json string")
    return ApplyInitialKickProcess(model, settings["Parameters"])


class ApplyInitialKickProcess(KM.Process):
    """
    Deflect the flag smoothly, then RELEASE it, to measure the FSI growth rate.

    Why the UP* sweep needs an excitation at all
    -------------------------------------------
    Released from rest, a sub-critical and a marginally super-critical flag are
    indistinguishable inside a 20 s window: t03d_UP25 sat in a symmetric,
    non-shedding wake for 16 s with the tip DECAYING to a 36 um static offset.
    Excited, every case instead yields a signed growth rate -- fit
    u_y(t) ~ A*exp(sigma*t)*cos(omega*t + phi) after release; sigma < 0 stable,
    sigma > 0 fluttering, and sigma(UP*) crossing zero IS the onset UP*.

    Why the deflection is RAMPED and not imposed at t = 0
    ----------------------------------------------------
    An instantaneous 1e-3 m initial displacement diverges the coupling. The
    fluid mesh starts undeformed, so the interface has to travel the full
    1e-3 m inside one dt=1e-4 step -> an implied wall velocity of 10 m/s into a
    fluid moving at 0.01 m/s. Measured on t03d_UP35: step 1 hit the 50-iteration
    limit with the residual GROWING 9.3e-3 -> 2.5e-2, step 2 was worse.

    Instead the deflection grows over `ramp_time` on a raised cosine
        s(t) = 0.5 * (1 - cos(pi * t / T)),
    which has zero slope at BOTH ends. Peak interface velocity is
    A*pi/(2T) = 3.9e-4 m/s (vs 10 m/s), and at t = T the flag arrives at full
    deflection with zero velocity -- a genuine "released from rest, deflected"
    initial condition reached without ever shocking the fluid.

    T defaults to 4.0 s to coincide with the end of the inlet ramp, so the
    release happens into fully developed Re=150 flow and the whole post-release
    record t in [4, 20] s is a clean constant-inflow decay/growth window.

    While t <= T the y-DOFs of the flag are FIXED to the prescribed shape (the
    structure is driven, not responding); at t > T they are freed exactly once
    and the coupled system evolves on its own. x-DOFs are never constrained.

    Shape u_y(x) = A*s(t)*(x_rel/L)^2 is zero in both value and slope at the
    clamped root, so it never fights the root constraint, and it has unit-order
    overlap with the first bending mode.

    Amplitude sizing: 1e-3 m is 6x the largest transient UP*=25 ever reached
    (1.68e-4 m) yet 5.5x below the hex mesh-motion limit (~5.5e-3 m).

    Restart-safe: the shape is a pure function of TIME, so a restart inside the
    ramp resumes it correctly, and a restart after release re-frees the DOFs
    without re-kicking. (The earlier initial-condition version was NOT.)
    """

    def __init__(self, model, params):
        KM.Process.__init__(self)
        default = KM.Parameters('''{
            "model_part_name" : "Structure",
            "amplitude"       : 1.0e-3,
            "ramp_time"       : 4.0,
            "direction"       : [0.0, 1.0, 0.0]
        }''')
        params.ValidateAndAssignDefaults(default)
        self.model_part = model[params["model_part_name"].GetString()]
        self.amplitude = params["amplitude"].GetDouble()
        self.ramp_time = params["ramp_time"].GetDouble()
        self.direction = [params["direction"][i].GetDouble() for i in range(3)]
        self.released = False
        self.x_root = None
        self.length = None
        self.clamped_ids = None

    def _geometry(self):
        if self.length is None:
            x0 = [node.X0 for node in self.model_part.Nodes]
            self.x_root = min(x0)
            self.length = max(x0) - self.x_root
            if self.length <= 0.0:
                raise Exception("ApplyInitialKickProcess: degenerate flag length (max X0 == min X0)")

            # The clamped root is held by constraints_process_list. This process
            # must never touch those DOFs: freeing DISPLACEMENT_Y there would
            # UNCLAMP the flag at release and let the whole beam translate.
            root = self.model_part.GetRootModelPart()
            clamped = root.GetSubModelPart("DISPLACEMENT_FixedDisplacement")
            self.clamped_ids = {node.Id for node in clamped.Nodes}
        return self.x_root, self.length

    def _movable(self):
        for node in self.model_part.Nodes:
            if node.Id not in self.clamped_ids:
                yield node

    def _release(self):
        if self.released:
            return
        for node in self._movable():
            node.Free(KM.DISPLACEMENT_Y)
        self.released = True
        KM.Logger.PrintInfo(
            "ApplyInitialKickProcess",
            f"t >= {self.ramp_time} s -> flag RELEASED (y-DOFs freed), "
            f"amplitude reached {self.amplitude} m")

    def ExecuteInitialize(self):
        x_root, length = self._geometry()
        KM.Logger.PrintInfo(
            "ApplyInitialKickProcess",
            f"ramped-release kick armed: amplitude={self.amplitude} m, "
            f"ramp_time={self.ramp_time} s, direction={self.direction}, "
            f"flag length={length:.4f} m, nodes={self.model_part.NumberOfNodes()}")

    def ExecuteInitializeSolutionStep(self):
        info = self.model_part.ProcessInfo
        time = info[KM.TIME]

        x_root, length = self._geometry()

        if time > self.ramp_time:
            self._release()   # no-ops after the first call, incl. after a restart
            return

        s = 0.5 * (1.0 - math.cos(math.pi * time / self.ramp_time))
        dy = self.direction[1]

        for node in self._movable():
            xr = (node.X0 - x_root) / length          # 0 at root, 1 at free tip
            value = self.amplitude * s * xr * xr * dy
            node.Fix(KM.DISPLACEMENT_Y)
            node.SetSolutionStepValue(KM.DISPLACEMENT_Y, 0, value)
