import os
import csv
import datetime
import cantera as ct
import numpy as np
from cac.constants import DATA_DIR


class PlumeSolution(ct.Solution):
    "Wrapper to allow assignment of custom attributes"

class PlumeReactor(ct.ExtensibleIdealGasConstPressureMoleReactor):

    entrainment_scalar = 1.0

    def __new__(cls, *args, **kwargs):
        # cloning happens in the Cython __cinit__, which only sees the
        # original constructor arguments; default it off here so the reactor
        # keeps the caller's PlumeSolution (custom attributes zenith_angle, M)
        if kwargs.get("clone"):
            raise ValueError(
                "PlumeReactor requires clone=False: the reactor phase must be "
                "the caller's PlumeSolution so custom attributes (zenith_angle,"
                " M) reach the extensible rates")
        kwargs.setdefault("clone", False)
        return super().__new__(cls, *args, **kwargs)

    def __init__(self, label, *args, **kwargs):
        # get some possible kwargs
        self.latitude = kwargs.pop("latitude", 0)
        self.longitude = kwargs.pop("longitude", 0)
        self.start_day = kwargs.pop("start_day", 0)
        self.start_time = kwargs.pop("start_time", 0) # hours
        self.altitude = kwargs.pop("altitude", 0) # meters
        self.no_change_species = kwargs.pop("no_change_species", [])
        super(PlumeReactor, self).__init__(label, *args, **kwargs)
        self.state_air = []
        self.enthalpy = []
        self.cp = []
        self.air_ids = []
        self.er_start = 0 # starting index for omega since time only moves forward
        self.phase.zenith_angle = self.calculate_solar_zenith_angle(0)
        self.zat = -1
        # open entrainment rate data
        self.entrainment = True
        with open(os.path.join(DATA_DIR, "entrainment-rates.csv"), "r") as f:
            rdr = csv.reader(f, delimiter=",")
            next(rdr)
            next(rdr)
            data = zip(*[r for r in rdr])
            self.tX, self.wX, self.tT, self.wT = [list(map(float, filter(lambda x: x, l))) for l in data]

    @property
    def TX_air(self):
        return self.state_air

    @TX_air.setter
    def TX_air(self, value):
        self.state_air = np.array(value)
        for i, v in enumerate(self.state_air[1:]):
            if v > 0:
                self.air_ids.append(i)

    @property
    def enthalpy_air(self):
        return self.enthalpy

    @enthalpy_air.setter
    def enthalpy_air(self, value):
        self.enthalpy = np.array(value)

    @property
    def cp_air(self):
        return self.cp

    @cp_air.setter
    def cp_air(self, value):
        self.cp = np.array(value)

    def log_rate_interpolation(self, x, x1, y1, x2, y2):
        nlog = np.log10
        logy = nlog(x/x1) * nlog(y2/y1) / nlog(x2/x1) + nlog(y1)
        return 10 ** logy

    def calculate_solar_zenith_angle(self, t):
        # calculate day number from start day, start time, and time
        time = t / 3600 + self.start_time# convert to hours
        days_ahead = time // 24
        time = time % 24 # get time remainder
        day_number = self.start_day + days_ahead # calculate day number
        # Convert latitude to radians (declination and hour angle are computed
        # in degrees and converted inside the arccos below)
        latitude_rad = np.radians(self.latitude)
        # Calculate the declination angle (Cooper approximation)
        declination = 23.45 * np.sin(np.radians((360/365) * (day_number - 81)))
        # Calculate the time correction factor
        time_correction = 4 * (self.longitude - 15 * 1) + 60 * 1
        # Calculate the solar hour angle
        solar_hour_angle = 15 * (time - 12) + time_correction
        # Calculate the geometric solar zenith angle. The J-rate lookup uses
        # this directly: the horizon-dip correction at cruise altitude
        # (~arccos(R/(R+h)) ~ 3 deg at 10 km) is far below the MCM photolysis
        # parameterization uncertainty and is intentionally not applied.
        solar_zenith_angle = np.arccos(np.sin(latitude_rad) * np.sin(np.radians(declination)) + np.cos(latitude_rad) * np.cos(np.radians(declination)) * np.cos(np.radians(solar_hour_angle)))
        solar_zenith_angle = np.clip(np.mod(solar_zenith_angle, 2*np.pi), 0, np.pi / 2)
        return solar_zenith_angle

    def pressure(self):
        return self.T * ct.gas_constant * self.mass / self.phase.mean_molecular_weight / self.volume

    # def after_update_state(self, y):
        # check for values greater than atmospheric
        # if self.air_ids:
        #     rids = []
        #     for ai in self.air_ids:
        #         if self.thermo.X[ai] >= self.state_air[ai+1]:
        #             self.state_air[ai+1] = 0
        #             rids.append(ai)
        #     # remove air ids
        #     for rid in rids:
        #         self.air_ids.remove(rid)

    def after_eval_walls(self, t):
        # runs inside the base eval before reaction rates are evaluated, so
        # the extensible rates see the current zenith angle and M (only one
        # delegate is allowed per method, so eval itself uses after_eval)
        if t != self.zat:
            self.zat = t
            self.phase.zenith_angle = self.calculate_solar_zenith_angle(t)
        # update M value
        self.phase.M = self.pressure() / (self.T * ct.boltzmann) / (100**3) # molec / cm^3

    def after_eval(self, t, LHS, RHS):
        # reduce change to 0 in no-change species
        if self.no_change_species:
            for sp in self.no_change_species:
                sid = self.component_index(sp)
                RHS[sid] = 0
                LHS[sid] = 1
        # entrainment model
        if self.entrainment:
            if len(self.state_air) == 0:
                raise Exception("PlumeReactor: TX_air not set")
            elif len(self.enthalpy) == 0:
                raise Exception("PlumeReactor: enthalpy_air not set")
            elif len(self.cp) == 0:
                raise Exception("PlumeReactor: cp_air not set")
            # calculate entrainment rate by logarithmic interpolation
            def entrain_loop(times, rates):
                for i in range(len(times) - 1):
                    if t < times[0]:
                        omega_ent = rates[0]
                        break
                    elif t >= times[i] and t < times[i+1]:
                        omega_ent = self.log_rate_interpolation(t, times[i], rates[i], times[i+1], rates[i+1])
                        break
                    elif t > times[-1]:
                        omega_ent = 1 / t
                return omega_ent * self.entrainment_scalar
            omega_T = entrain_loop(self.tT, self.wT)
            omega_X = entrain_loop(self.tX, self.wX)
            # find most from ideal gas law
            T,P = self.phase.TP
            Nt = P * self.volume / ct.gas_constant / self.T
            # addition of value to energy equation for thermal entrainment
            RHS[0] -= omega_T * (self.T - self.state_air[0]) * self.mass * self.phase.cp_mass
            # addition of value for species equation entrainment
            for i in self.air_ids:
                RHS[i+1] += omega_X * self.state_air[i+1] * Nt


class DilutionReactor(ct.ExtensibleIdealGasConstPressureMoleReactor):
    # NOTE: uses the 4.0 default clone=True, which reproduces the fork-era
    # snapshot-at-construction semantics; multizone_combustor mutates the
    # shared `fuel` Solution to the air state after constructing these
    # reactors and relies on the reactor keeping the construction state.

    def __init__(self, *args, mdot, beta_da, beta_mixing, **kwargs):
        # pop variables
        self.zloc = kwargs.pop("zloc", 0.0)
        self.mixing_scale = kwargs.pop("mixing_scale", 0.55)
        self.dilution_scale_start = kwargs.pop("dilution_scale_start", 0.95)
        self.dilution_scale_end = kwargs.pop("dilution_scale_end", 1.0)
        self.total_length = kwargs.pop("total_length", 0.075) # meters
        self.flow_area = kwargs.pop("flow_area", 0.15) # meters squared
        # initialize super class
        super().__init__(*args, **kwargs)
        # new variables
        self.mass_flow_rate = mdot
        # constants
        self.beta_da = beta_da
        self.beta_mixing = beta_mixing
        self.enthalpy = []
        self.mf_air = []
        self.enthalpy_mass = 0

    @property
    def partial_enthalpy_air(self):
        return self.enthalpy

    @partial_enthalpy_air.setter
    def partial_enthalpy_air(self, value):
        self.enthalpy = np.array(value)

    @property
    def enthalpy_mass_air(self):
        return self.enthalpy_mass

    @enthalpy_mass_air.setter
    def enthalpy_mass_air(self, value):
        self.enthalpy_mass = value

    @property
    def mass_fractions_air(self):
        return self.mf_air

    @mass_fractions_air.setter
    def mass_fractions_air(self, value):
        self.mf_air = np.array(value)

    def get_beta(self, z):
        # a zone that has finished traversing (zloc frozen at total_length)
        # must stop exchanging while it waits for its sibling stream — an
        # inclusive upper bound here leaves the dilution window active at
        # zloc == L and flushes the finished zone to pure air
        if self.zloc >= self.total_length * self.dilution_scale_end:
            return 0
        if self.zloc >= 0 and self.zloc <= self.total_length * self.mixing_scale:
            return self.beta_mixing
        elif self.zloc >= self.dilution_scale_start * self.total_length:
            return self.beta_da
        return 0

    def after_initialize(self, t0):
        self.n_vars += 2
        self.i_z = self.n_vars - 2
        self.i_mdot = self.n_vars - 1

    def after_get_state(self, y):
        y[self.i_z] = self.zloc
        y[self.i_mdot] = self.mass_flow_rate

    def after_update_state(self, y):
        self.zloc = y[self.i_z]
        self.mass_flow_rate = y[self.i_mdot]

    def replace_eval(self, t, LHS, RHS):
        if len(self.partial_enthalpy_air) == 0:
            raise Exception("DilutionReactor: partial_enthalpy_air not set")
        elif self.enthalpy_mass_air == 0:
            raise Exception("DilutionReactor: enthalpy_mass_air not set")
        elif len(self.mass_fractions_air) == 0:
            raise Exception("DilutionReactor: mass_fractions_air not set")
        # current beta
        beta = self.get_beta(self.zloc)
        mws = self.phase.molecular_weights
        Y = self.phase.Y
        n = self.get_state()
        rates = self.phase.net_production_rates
        brhoa = beta / self.phase.density / self.flow_area
        # added equations for dilution
        RHS[self.i_z] = self.mass_flow_rate / self.phase.density / self.flow_area if self.zloc < self.total_length else 0
        RHS[self.i_mdot] = beta * RHS[self.i_z]
        # update to energy equation for dilution
        LHS[0] = self.phase.cp_mass
        RHS[0] = - np.sum(self.phase.partial_molar_enthalpies * rates) / self.phase.density
        RHS[0] += brhoa * (self.enthalpy_mass_air - np.sum(self.phase.partial_molar_enthalpies / self.phase.molecular_weights * self.mass_fractions_air))
        # species equations for a Lagrangian slug entraining air: the slug mass
        # grows as dm/dt = brhoa * m (mirroring dmdot/dt = brhoa * mdot), so
        #   dn_i/dt = omega_i * V + (dm/dt) * Y_air_i / W_i
        # which reduces to dY_i/dt = W_i*omega_i/rho + brhoa*(Y_air_i - Y_i).
        # Scaling the chemical source by mdot/mass and the entrainment source by
        # mass_flow_rate instead of mass makes the dilution follow
        # mdot**(-mdot/mass) rather than mdot**(-1)
        for i in range(self.phase.n_species):
            RHS[i+1] = rates[i] * self.volume
            RHS[i+1] += brhoa * self.mass * self.mass_fractions_air[i] / mws[i]

    def before_component_index(self, name):
        if name == 'zloc':
            return self.i_z
        elif name == 'mdot':
            return self.mass_flow_rate

    def before_component_name(self, i):
        if i == self.i_z:
            return 'zloc'
        elif i == self.i_mdot:
            return 'mdot'
