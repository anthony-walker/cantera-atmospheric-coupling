import os
import inspect
import numpy as np
import cantera as ct
import importlib.util as iu
from cac.constants import DATA_DIR

mcm_complex_rates = None
mcm_complex_funcs = None


class ScaledArrheniusData(ct.ExtensibleRateData):
    __slots__ = ("M", "T")

    def __init__(self):
        self.M = None
        self.T = None

    def update(self, gas):
        if self.M != gas.M or self.T != gas.T:
            self.M = gas.M
            self.T = gas.T
            return True
        else:
            return False



@ct.extension(name="scaled-arrhenius", data=ScaledArrheniusData)
class ScaledArrheniusRate(ct.ExtensibleRate):
    __slots__ = ("A", "b", "Ea", "scalar", "conversion")

    def set_parameters(self, node, units):
        self.A = node["A"]
        self.b = node["b"]
        self.Ea = node["Ea"]
        self.scalar = node.get("scalar", 1)
        # node.units is the effective unit system including any per-reaction
        # units directive, which Cantera consumes before the node reaches
        # Python (a plain node.get("units") is always None here)
        self.conversion = node.units.convert_rate_coeff_to(1, units)

    def get_parameters(self, node):
        node["A"] = self.A
        node["b"] = self.b
        node["Ea"] = self.Ea
        node["scalar"] = self.scalar

    def eval(self, data):
        return self.A * np.exp(-self.Ea / data.T) * (data.T ** self.b) * self.conversion


class ZenithAngleData(ct.ExtensibleRateData):
    __slots__ = ("zenith_angle", "cza")

    def __init__(self):
        self.zenith_angle = None

    def update(self, gas):
        if self.zenith_angle != gas.zenith_angle:
            self.zenith_angle = gas.zenith_angle
            self.cza = np.cos(self.zenith_angle)
            return True
        else:
            return False


@ct.extension(name="zenith-angle-rate", data=ZenithAngleData)
class ZenithAngleRate(ct.ExtensibleRate):
    __slots__ = ("ell", "m", "n", "scalar", "conversion")

    def set_parameters(self, node, units):
        self.ell = node["l"]
        self.m = node["m"]
        self.n = node["n"]
        self.scalar = node.get("scalar", 1)
        self.conversion = node.units.convert_rate_coeff_to(1, units)

    def get_parameters(self, node):
        node["l"] = self.ell
        node["m"] = self.m
        node["n"] = self.n
        node["scalar"] = self.scalar

    def eval(self, data):
        rate = self.ell * data.cza**self.m * np.exp(-self.n / data.cza) * self.scalar * self.conversion
        return rate


class FunctionData(ct.ExtensibleRateData):
    __slots__ = ("thermo", "state", "T", "M", "Y", "ro2_sums")

    def __init__(self):
        self.thermo = None
        self.state = None
        self.T = None
        self.M = None
        self.Y = None
        self.ro2_sums = {}

    def update(self, gas):
        # the rate functions consume T, M, RO2, and species concentrations,
        # all determined by the state vector — recompute whenever it changes.
        # (The old identity compare `self.thermo != gas` was True only on the
        # first call, freezing every function-rate for the rest of the run.)
        # T/M/Y are cached here once per state change because reading them
        # through the Cython properties inside every FunctionRate.eval call
        # (517 rates x full 854-species Y copies) dominated production
        # runtime (~98% of CPU, profiled 2026-08-13).
        self.thermo = gas
        if self.state is None or not np.array_equal(self.state, gas.state):
            self.state = np.copy(gas.state)
            self.T = gas.T
            self.M = getattr(gas, "M", None)
            self.Y = gas.Y
            self.ro2_sums = {}  # shared per-ro2file sums, filled lazily
            return True
        return False

@ct.extension(name="function-rate", data=FunctionData)
class FunctionRate(ct.ExtensibleRate):
    __slots__ = ("function", "pyfile", "ro2_species", "fargs", "conversion",
                 "ro2_file", "ro2_idx", "arg_plan")

    def set_parameters(self, node, units):
        fcn_name = node["function"]
        # get ro2_species
        ro2_sumfile = node.get("ro2file", "")
        self.ro2_file = ro2_sumfile
        self.ro2_idx = None
        self.arg_plan = None
        prefix = ro2_sumfile.split("-")[0]
        ro2_sumfile = os.path.join(DATA_DIR, prefix, ro2_sumfile)
        with open(ro2_sumfile, "r") as f:
            content = f.read()
            self.ro2_species = [sp.strip() for sp in content.split("\n")[:-1]]
        # this accesses a global module and assigns functions
        global mcm_complex_rates
        global mcm_complex_funcs
        if mcm_complex_rates is None:
            pyfile = node.get("pyfile")
            prefix = pyfile.split("_")[0]
            filename = os.path.join(DATA_DIR, prefix, pyfile)
            modname = pyfile.split(".")[0]
            spec = iu.spec_from_file_location(modname, filename)
            mcm_complex_rates = iu.module_from_spec(spec)
            spec.loader.exec_module(mcm_complex_rates)
            mcm_complex_funcs = dict(inspect.getmembers(mcm_complex_rates, inspect.isfunction))
        # assign function
        self.function = mcm_complex_funcs[fcn_name]
        self.fargs = inspect.getfullargspec(self.function).args
        self.conversion = node.units.convert_rate_coeff_to(1, units)


    def get_parameters(self, node):
        node["function"] = self.function.__name__


    def _build_plan(self, gas):
        # resolve species names to indices once; string lookups per eval were
        # the production hot spot
        plan = []
        for a in self.fargs:
            if a == "T":
                plan.append((0, 0))
            elif a == "RO2":
                plan.append((1, 0))
            elif a == "M":
                plan.append((2, 0))
            else:
                plan.append((3, gas.species_index(a)))
        if self.ro2_species and any(k == 1 for k, _ in plan):
            self.ro2_idx = [gas.species_index(sp) for sp in self.ro2_species]
        self.arg_plan = plan

    def eval(self, data):
        if self.arg_plan is None:
            self._build_plan(data.thermo)
        # RO2 sum is identical for every rate sharing the ro2file — compute it
        # once per state change and share it through the data object.
        # NOTE: mass-fraction weighting (Y*M) is NOT a physical number density
        # (that would be X*M), but the AtChemOnline reference in
        # cac/data/verification was configured from gas.Y values (see
        # Xatms.txt generation), so both sides of the MCM verification share
        # this convention and switching to X here alone degrades the
        # comparison; regenerate the AtChem reference before changing it
        ro2_frac = 0
        if self.ro2_idx is not None:
            ro2_frac = data.ro2_sums.get(self.ro2_file)
            if ro2_frac is None:
                Y = data.Y
                ro2_frac = 0.0
                for i in self.ro2_idx:
                    ro2_frac += Y[i]
                data.ro2_sums[self.ro2_file] = ro2_frac
        # evaluate the function
        built_args = []
        for kind, idx in self.arg_plan:
            if kind == 0:
                built_args.append(data.T)
            elif kind == 1:
                built_args.append(ro2_frac * data.M)
            elif kind == 2:
                built_args.append(data.M)
            else:
                built_args.append(data.Y[idx] * data.M)
        # convert based on argument length
        rate = self.function(*built_args) * self.conversion
        return rate
