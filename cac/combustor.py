import os
import sys
import csv
import h5py
import yaml
import click
import numpy
import warnings
import pandas as pd
import cantera as ct
import scipy.stats as stats
from scipy.optimize import brentq, fsolve
from scipy.optimize import curve_fit
from scipy.interpolate import interp1d
import matplotlib.pyplot as plt
from cac.merger import map_models_wrapped
from cac.constants import DATA_DIR, NO_AS_NO2
from cac.reactors import PlumeSolution, PlumeReactor, DilutionReactor

PRECONDITIONED = True
HIGH_TOLERANCE = True
ENGINE_MODEL = "7B"
def reformat_hdf5(hf_name):
    with h5py.File(hf_name, "r+") as hf:
        arr = hf["thermo"]['data']
        Y_data = hf["thermo"]["data"]["Y"]
        nsp = Y_data.shape[1]
        Y_arr = Y_data[()]
        # create species data sets
        for i, c in enumerate(arr.attrs["components"][2:2+nsp]):
            try:
                del hf[f"Y_{c}"] # delete it if it exists
            except:
                pass
            hf.create_dataset(f"Y_{c}", data=Y_arr[:, i])
        # write the rest of the data out
        other_keys = list(arr.keys())
        other_keys.remove("Y")
        for n in other_keys:
            data = hf["thermo"]["data"][n][()]
            try:
                del hf[n] # delete it if it exists
            except:
                pass
            hf.create_dataset(n, data=data)
        # delete thermo group
        del hf["thermo"]

def get_debug_atmosphere():
    spec = ct.Species.list_from_file(os.path.join(DATA_DIR, "atmosphere.yaml"))
    spec_gas = PlumeSolution(thermo='ideal-gas', kinetics="gas", species=spec)
    ys = """
    - A: 7.23e+08
      Ea: 0.0
      b: 0.0
      equation: SO3 + H2O => SA
      pyfile: atmosphere_complex_rates.py
      ro2file: atmosphere-ro2-sum.txt
      species-names: H2O
      type: complex-rate
      """
    R = ct.Reaction.list_from_yaml(ys, spec_gas)
    for r in R:
        spec_gas.add_reaction(r)
    atmosphere = PlumeReactor(spec_gas)
    return atmosphere


def pressure(r):
    return r.T * ct.gas_constant * r.mass / r.phase.mean_molecular_weight / r.volume


def print_reactor_stats(net, r):
        print(f"Integrated to {net.time}..")
        print(r.mass)
        print(r.T)
        print(r.volume)
        print(r.density)
        print(pressure(r))
        print()


def new_network(r, precon=None, hightol=None):
    """Build a reactor network. `hightol` defaults to the module setting;
    combustor stages pass False because tolerance requirements are
    stage-dependent (see the call sites)."""
    if precon is None:
        precon = PRECONDITIONED
    if hightol is None:
        hightol = HIGH_TOLERANCE
    # setup reactor network
    net = ct.ReactorNet(r)
    net.derivative_settings = {"skip-falloff": False,
                            "skip-third-bodies": False,
                            "skip-coverage-dependence": True,
                            "skip-electrochemistry": True,
                            "skip-flow-devices": True,
                            "skip-walls": True}
    net.max_steps = int(5e6)
    if hightol:
        net.rtol = 1e-16
        net.atol = 1e-20
    # setup preconditioner
    if precon:
        net.preconditioner = ct.AdaptivePreconditioner()
    net.initialize()
    return net


def print_state_TP(T, P, i):
    print()
    print(80 * "*")
    tp_str = f"STATE {i}: {T:.2f}, {P:.0f}"
    ast_len = (80 - len(tp_str)) // 2
    print(ast_len * "*" + tp_str + ast_len * "*")
    print(80 * "*")
    print()


def steady_state_advance(net, reactor, solarr):
        # get default tolerances:
        atol = net.atol
        residual_threshold = 1e-4
        max_steps = 10000
        max_state_values = net.get_state()  # denominator for feature scaling
        for step in range(max_steps):
            previous_state = net.get_state()
            solarr.append(reactor.phase.state, U=0.0, z=0.0, t=net.time)
            # take 10 steps (just to increase speed)
            for n1 in range(10):
                net.step()
            state = net.get_state()
            max_state_values = numpy.maximum(max_state_values, state)
            # determine feature_scaled residual
            residual = numpy.linalg.norm((state - previous_state)
                / (max_state_values + atol)) / numpy.sqrt(net.n_vars)
            if residual < residual_threshold:
                break
        if step == max_steps - 1:
            raise ct.CanteraError('Maximum number of steps reached before'
                               ' convergence below maximum residual')


def adjust_volume_to_preserve_mass(r, tm):
    # adjust volume such that mass is
    step = 1e-6
    vp = False
    vm = False
    while not numpy.isclose(r.mass, tm, rtol=1e-12, atol=1e-16):
        if r.mass > tm:
            r.volume -= step
            vm = True
        elif r.mass < tm:
            r.volume += step
            vp = True
        # adjust step if both were visited
        if vm and vp:
            step /= 2
            vm = False
            vp = False


def _load_deck():
    # blank rows in the cycle decks become NaN and poison interp1d
    deck = pd.read_csv(os.path.join(DATA_DIR, "verification", f'CFM56-{ENGINE_MODEL}-737.csv'), delimiter=",", engine="python")
    return deck.dropna(how="all")


def get_prop_by_thrust_level(thrust_level, prop):
    cycle_data = _load_deck()
    propty = cycle_data[prop].values
    thrust = cycle_data['NetThrust[kN]']
    thrust_percents = thrust / numpy.amax(thrust)
    zipped = list(zip(thrust_percents, propty))
    thrust_percents, propty = zip(*sorted(zipped, key=lambda x: x[0]))
    for i in range(len(thrust_percents)):
        if numpy.isclose(thrust_level, thrust_percents[i], rtol=1e-2):
            return propty[i]
    # interpolate for values
    propty_func = interp1d(thrust_percents, propty)
    return propty_func(thrust_level)


def get_mass_flow_thrust_data(thrust_level):
    cycle_data = _load_deck()
    ma = cycle_data['W3[kg/s]'].values
    mf = cycle_data['Wf[kg/s]'].values
    thrust = cycle_data['NetThrust[kN]']
    thrust_percents = thrust / numpy.amax(thrust)
    zipped = list(zip(thrust_percents, thrust, mf, ma))
    thrust_percents, thrust, mf, ma = zip(*sorted(zipped, key=lambda x: x[0]))
    for i in range(len(thrust_percents)):
        if numpy.isclose(thrust_level, thrust_percents[i], rtol=1e-2):
            return mf[i], ma[i], mf[-1], ma[-1]
    # interpolate for values
    mdot_fuel_func = interp1d(thrust_percents, mf)
    mdot_air_func = interp1d(thrust_percents, ma)
    thrust_func = interp1d(thrust_percents, thrust)
    thrust = thrust_func(thrust_level)
    mdot_fuel = mdot_fuel_func(thrust_level)
    mdot_air = mdot_air_func(thrust_level)
    mdot_fuel_to = mf[-1]
    mdot_air_to = ma[-1]
    return mdot_fuel, mdot_air, mdot_fuel_to, mdot_air_to


def get_interpolated_property(v1, prop1, prop2):
    cycle_data = _load_deck()
    p1 = cycle_data[prop1].values
    p2 = cycle_data[prop2].values
    zipped = list(zip(p1, p2))
    p1, p2 = zip(*sorted(zipped, key=lambda x: x[0]))
    for i in range(len(p1)):
        if numpy.isclose(v1, p1[i], rtol=1e-2):
            return p2[i]
    interp_func = interp1d(p1, p2)
    return interp_func(v1)


def get_mean_equivalence_ratio_from_data(thrust_level):
    cycle_data = pd.read_csv(os.path.join(DATA_DIR, "verification", 'equiv_mean.csv'), delimiter=",", engine="python")
    phi_values = cycle_data["phi_mean"].values
    thrust_values = cycle_data["thrust_level"].values
    zipped = list(zip(thrust_values, phi_values))
    thrust_values, phi_values = zip(*sorted(zipped, key=lambda x: x[0]))
    for i in range(len(thrust_values)):
        if numpy.isclose(thrust_level, thrust_values[i], rtol=1e-2):
            return phi_values[i]
    interp_func = interp1d(thrust_values, phi_values)
    return interp_func(thrust_level)


def multizone_combustor(fuel, thrust_level, equiv_pz, X_fuel, X_air, **kwargs):
    # default parameters
    thermo_states = kwargs.get("thermo_states", {"T":[], "P":[]})
    n_pz = kwargs.get("n_pz", 21)
    n_pz += 1 if n_pz % 2 == 0  else 0 # ensure always odd
    # PZ constants recalibrated 2026-12-28 jointly against the ICAO EDB EIs, with
    # NOx counted as NO2, and the Brink Fig. 4-8 profiles
    # (study/calibration/level_results.jsonl, tag U-v80-t45)
    mixing_param = kwargs.get("mixing_param", 0.45) # phi-distribution width
    volume = kwargs.get("volume", 0.008) # m^3 total PZ volume
    mdot_fuel, mdot_air, mdot_fuel_takeoff, mdot_air_takeoff = get_mass_flow_thrust_data(thrust_level)
    # initial pressure and temperature
    P_i = get_prop_by_thrust_level(thrust_level, "Pt3[kPa]") * 1000
    T_i = get_prop_by_thrust_level(thrust_level, "Tt3[K]")
    print_state_TP(T_i, P_i, f"cst:{thrust_level:0.2f}")
    thermo_states["T"] = thermo_states.get("T", []) + [f"{T_i:0.2f}"]
    thermo_states["P"] = thermo_states.get("P", []) + [f"{P_i:0.2f}"]
    assert thrust_level <= 1.0
    sz_phi_ratio = kwargs.get("sz_phi_ratio", 0.5) # phi_SZ / phi_PZ design ratio
    equiv_sec_zone = kwargs.get("equiv_sz", sz_phi_ratio * equiv_pz)
    outdir = kwargs.get("outdir", "./")
    name_id = kwargs.get("name_id", "")
    lhv_data = kwargs.get("lhv_data", 43.5e6) # Lower heating value of fuel in data set J/kg
    lhv_model = kwargs.get("lhv_model", 43.1e6)
    fuel_scalar = kwargs.get("fuel_scalar", lhv_data / lhv_model)
    mdot_fuel *= fuel_scalar
    # secondary-zone design parameters (Brink 2020, Tables 4.1/4.2), exposed as
    # kwargs so calibration studies can override them. A_sz is the total duct
    # cross-section shared by the two mixing streams (flow_area = A_sz/2 each);
    # the mixing lengths are Brink's calibrated values, which also match the
    # digitized Fig. 4-8 profile plateaus
    # 0.15 from the 2026-12-28 recalibration against the PRODUCTION fuel
    # mechanism (combustor-sox-nox); the constants do not transfer between fuel
    # mechanisms, and the campaign -- not the polimi verification fuel -- is what
    # the results report. Tag U-v80-t45 in study/calibration/level_results.jsonl.
    # The earlier 0.26 was fitted to NO + NO2 by mass, which reads 1.5x low.
    A_sz = kwargs.pop("A_sz", 0.15) # meters squared
    L_sz = kwargs.get("L_sz", 0.075) # m
    f_sm = kwargs.get("f_sm", 0.5) # fraction of mass flow in slow mixing
    f_fm = 1 - f_sm
    l_sa_sm = kwargs.get("l_sa_sm", 0.55)
    l_sa_fm = kwargs.get("l_sa_fm", 0.055)
    l_dae = kwargs.get("l_dae", 1)
    l_das = kwargs.get("l_das", 0.95)
    # different fueling options for equiv ratio
    if (kwargs.get("use_total_equiv", False)):
        print("Using total equivalence ratio option")
        phi_across = equiv_pz
        # combustor design air splits: geometry constants of the CFM56 combustor
        # family, anchored at the 7B takeoff design point with phi_PZ = 1.77 and
        # phi_SZ = sz_phi_ratio * phi_PZ (recalibrated s = 0.50 -> f_air_sa
        # 0.521, replacing the pre-recalibration 0.635). Deliberately NOT
        # derived from the active deck: the 5B mission deck's takeoff row gives
        # f_air_pz = 0.167, which drives phi_PZ beyond flammability (~5.4 at
        # total phi 0.9) and blows out the primary zone.
        f_air_pz = {"7B": 0.2607, "5B": 0.2607}.get(ENGINE_MODEL, 0.2607)
        f_air_sa = {"7B": 0.5214, "5B": 0.5214}.get(ENGINE_MODEL, 0.5214)
        f_air_da = (1 - f_air_sa - f_air_pz)
        # keys for mixture
        akeys = [fuel.species_index(x.split(":")[0].strip()) for x in X_air.split(",")]
        fkeys = [fuel.species_index(x.split(":")[0].strip()) for x in X_fuel.split(",")]
        # stoichiometric fuel/air: the fuel stream is the fuel-component mass
        # fraction of the stoichiometric mixture, so scale by the summed fuel
        # mass fraction (summing mdot_fuel/Y_i per component instead multiplies
        # the mixture flow by roughly the component count)
        fuel.TP = T_i, P_i
        fuel.set_equivalence_ratio(1.0, X_fuel, X_air)
        mdot_st = mdot_fuel / numpy.sum(fuel.Y[fkeys])
        mdot_air_st= numpy.sum(mdot_st * fuel.Y[akeys])
        FARst = mdot_fuel / mdot_air_st
        # total air flow
        mdot_air =  mdot_air_st / phi_across
        FAR = mdot_fuel / mdot_air
        # find primary zone equivalence ratio
        equiv_pz = mdot_fuel / (mdot_air * f_air_pz) / FARst
        equiv_sec_zone = sz_phi_ratio * equiv_pz
    else:
        FARst = kwargs.get("FARst", 0.068) # This value substantially impacts EIs
        # adjustments to airflow can better fit thesis data but overall behavior seems
        # to mostly correct
        FAR = get_prop_by_thrust_level(thrust_level, "FAR")
        # fraction of total air
        f_air_pz = mdot_fuel_takeoff * fuel_scalar / (mdot_air_takeoff * equiv_pz * FARst)
        f_air_sa = mdot_fuel_takeoff * fuel_scalar / (equiv_sec_zone * FARst * mdot_air_takeoff)
        f_air_da = (1 - f_air_sa - f_air_pz)
    # check the phi across
    phi_across = FAR / FARst
    # check the dilution air
    if f_air_da < 0:
        print("Not enough dilution air, f_air_da set to 0")
        f_air_da = 0
    # update mass flow rates
    mdot = mdot_air * f_air_pz + mdot_fuel
    # now determine mean equiv ratio with takeoff air and mdot fuel
    equiv_mean = mdot_fuel / (mdot_air * f_air_pz * FARst)
    # calculated parameters
    beta_sa_sm = f_air_sa * f_sm * mdot_air / (l_sa_sm * L_sz)
    beta_sa_fm = f_air_sa * f_fm * mdot_air / (l_sa_fm * L_sz)
    # dilution air splits between the two mixing streams like the secondary
    # air; a shared unsplit rate would double-count f_air_da
    beta_da_sm = f_air_da * f_sm * mdot_air / (l_dae - l_das) / L_sz
    beta_da_fm = f_air_da * f_fm * mdot_air / (l_dae - l_das) / L_sz
    # calculate phi values
    # lean bound of the phi distribution: parcels below the lean flammability
    # limit extinguish outright in a steady-state PSR, passing fuel through
    # unburned (at idle, equiv_min=0.3 left 14% of PZ mass flow dead)
    equiv_min = kwargs.get("equiv_min", 0.42)
    equiv_max = kwargs.get("equiv_max", 4.5)
    sigma = mixing_param * equiv_mean
    # the distribution spans +/-2 sigma about the mean, each side clipped
    # independently to [equiv_min, equiv_max].
    phi_fuel = lambda phi: phi * FARst / (1 + phi * FARst) # fuel mass fraction
    def zone_distribution(center):
        lo = max(equiv_min, center - 2 * sigma)
        hi = min(equiv_max, center + 2 * sigma)
        p = numpy.linspace(lo, hi, n_pz)
        w = numpy.exp(-(p - center) ** 2 / (2 * sigma ** 2))
        return p, w / numpy.sum(w)
    # Clipping the lean tail leaves the burning zones richer than the mean, so on
    # their own they would carry more fuel than the deck supplies. The clipped
    # parcels are air the fuel has not reached: that air bypasses the flame zones
    # and rejoins the burned gas before the secondary zone, in the amount that
    # makes the zones carry exactly the deck fuel flow.
    fuel_ratio = lambda p, w: phi_fuel(equiv_mean) / numpy.sum(w * phi_fuel(p))
    if n_pz > 1:
        center = equiv_mean
        phis, weights = zone_distribution(center)
        if fuel_ratio(phis, weights) > 1:
            # little or no clipping: a slight fuel deficit, removed by a small shift
            center = brentq(lambda c: fuel_ratio(*zone_distribution(c)) - 1,
                            equiv_mean, equiv_mean + sigma, xtol=1e-12)
            phis, weights = zone_distribution(center)
        coeff = 0.5 * (phis[-1] - phis[0]) / sigma
    else:
        center, phis, weights, coeff = equiv_mean, numpy.array([equiv_mean]), numpy.ones(1), 0.0
    burning_fraction = min(1.0, fuel_ratio(phis, weights))
    mass_flow_fractions = burning_fraction * weights
    mfs = mass_flow_fractions * mdot
    mdot_unmixed = (1 - burning_fraction) * mdot
    thermo_states["phi_center"] = float(center)
    thermo_states["unmixed_air_fraction"] = float(1 - burning_fraction)
    assert numpy.isclose(numpy.sum(mfs) + mdot_unmixed, mdot)
    # add to thermo states
    split_volumes = volume * mass_flow_fractions # split over zones
    # add all calculated parameters to output
    thermo_states["FAR"] = float(FAR)
    thermo_states["FARst"] =  float(FARst)
    thermo_states["mdot_fuel"] = float(mdot_fuel)
    thermo_states["mdot_air"] = float(mdot_air)
    thermo_states["mdot_in"] = float(mdot)
    thermo_states["f_air_pz"] = float(f_air_pz)
    thermo_states["f_air_sa"] = float(f_air_sa)
    thermo_states["use_total_equiv"] = kwargs.get("use_total_equiv", False)
    thermo_states["phi_sz"] = float(equiv_sec_zone)
    thermo_states["phi_pz"] = float(equiv_pz)
    thermo_states["phi_mean"] = float(equiv_mean)
    thermo_states["phi_across"] = float(phi_across)
    thermo_states["thrust_level"] = float(thrust_level)
    thermo_states["phi_distribution"] = [float(p) for p in phis]
    thermo_states["mass_flow_fraction_distribution"] = [float(p) for p in mass_flow_fractions]
    thermo_states["mass_flow_distribution"] = [float(p) for p in mfs]
    thermo_states["n-deviations"] = float(coeff)
    thermo_states["n-reactors"] = int(n_pz)
    # for testing purposes
    if kwargs.get("norun", False):
        # output the initial composition
        fuel.TP = T_i, P_i
        fuel.set_equivalence_ratio(equiv_mean, X_fuel, X_air, basis="mole")
        # attempt to make directory
        try:
            os.mkdir("initials")
        except:
            pass
        initial_states = ct.SolutionArray(fuel, extra=["time", "moles", "mass", "volume"])
        nmoles = P_i * volume / ct.gas_constant / T_i
        mass = nmoles * fuel.mean_molecular_weight
        initial_states.append(fuel.state, time=0, volume=volume, moles=nmoles, mass=mass)
        # write out state and reformat
        is5 = os.path.join("initials", f"initial-states-{name_id}.hdf5")
        initial_states.save(is5, overwrite=True, name="thermo")
        reformat_hdf5(is5)
        states_file = os.path.join("initials", f"thermo-states-{name_id}.yaml")
        with open(states_file, "w") as f:
            yaml.dump(thermo_states, f)
        # throw a warning
        warnings.warn("Ran in no-run mode")
        return None, None
    # create number of reactors
    reactors = []
    integration_success = []
    extinguished = []   # PZ reactors held at the unburned inlet state
    tres_pz = []
    def pz_reactor(i):
        """Burning reactor for zone i with its flows, and its residence time."""
        # reset fuel object
        fuel.TP = T_i, P_i
        fuel.set_equivalence_ratio(phis[i], X_fuel, X_air, basis="mole")
        # residence time from the inlet mixture density, tau = rho V / mdot
        # (Brink Eq. 3.6 as printed inverts this; cf. his Eq. 3.47)
        tres = fuel.density * split_volumes[i] / mfs[i]
        # create reservoirs
        inlet = ct.Reservoir(fuel)
        outlet = ct.Reservoir(fuel)
        # create reactor
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fuel.equilibrate("HP")
        reactor = ct.IdealGasConstPressureMoleReactor(fuel)
        reactor.volume = split_volumes[i]
        # connect
        ct.MassFlowController(inlet, reactor, mdot=lambda t, m=mfs[i]: m)
        # the outflow matches the inflow exactly. A PressureController would add
        # K * (P_reactor - P_outlet), and this reactor holds its pressure fixed, so
        # the rounding error in that difference (~1e-5 Pa) never decays: it drains
        # or fills the reactor over the run, shifting its residence time and, in
        # the worst case, emptying it until the flame blows out
        ct.MassFlowController(reactor, outlet, mdot=lambda t, m=mfs[i]: m)
        return reactor, tres

    for i in range(n_pz):
        reactor, tres = pz_reactor(i)
        reactors.append(reactor)
        tres_pz.append(tres)
        # create a network and integrate the reactor to residence time
        # it is faster and more stable to integrate them all separately than together
        # combustor species are >= 1e-8, so default tolerances reproduce the
        # rtol 1e-16 state bit-identically at ~1/44 the cost; the plume leg is
        # the opposite (trace radicals below the default atol) and keeps tight
        # tolerances -- see new_network
        net = new_network([reactors[i]], hightol=False)
        net.max_time_step = 0.1
        startState = reactors[i].phase.TPX
        # setup some restarts for failed cases: shrink the step, then escalate to
        # tight tolerances (loose tolerances are bit-identical when they converge
        # but are what fails on the stiffest compositions)
        success = False
        attempts = [dict(max_time_step=0.1, hightol=False),
                    dict(max_time_step=0.02, hightol=False),
                    dict(max_time_step=0.1, hightol=True),
                    dict(max_time_step=0.02, hightol=True)]
        for j, cfg in enumerate(attempts):
            try:
                net.advance(100 * tres)
                success = True
                break
            except Exception as e:
                print(e)
                print(f"Failed PZ integration (attempt {j+1}/{len(attempts)}), "
                      f"retrying with max_time_step={cfg['max_time_step']} "
                      f"hightol={cfg['hightol']}...")
                reactors[i].phase.TPX = startState
                reactors[i].syncState()
                reactors[i].volume = split_volumes[i]
                # mutate the existing network: a reactor cannot be handed to a
                # second ReactorNet, so escalate tolerances in place
                if cfg["hightol"]:
                    net.rtol, net.atol = 1e-16, 1e-20
                net.initial_time = 0 # reset time to 0
                net.max_time_step = cfg["max_time_step"]
                net.initialize()
        # add all successful integration attempts
        integration_success.append(success)
    # go through any unsuccessful attempts
    for p, sv in enumerate(integration_success):
        if not sv:
            print(f"Reactor case {p} failed...")
            # turn off preconditioning in unsuccessful cases
            try:
                # start over with a new reactor: one cannot join a second network,
                # and the failure may have left this one on the unburned branch
                reactors[p], _ = pz_reactor(p)
                # last resort: no preconditioner, tight tolerances. max_time_step
                # is 1e-2 rather than 1e-4 -- the tiny step made this fallback
                # grind for hours before failing anyway on stiff cases
                net = new_network([reactors[p]], precon=False, hightol=True)
                net.max_time_step = 1e-2
                net.advance(100 * tres_pz[p])
                integration_success[p] = True
            except Exception as e:
                print(e)
                # A reactor that cannot hold a steady solution sits on the lean
                # extinction boundary (the failures show T diverging with the
                # step at hmin). Extinction is physical -- the same thing the
                # idle distribution does explicitly -- so hold this zone at its
                # unburned inlet state and carry on, recording it rather than
                # failing the whole case.
                print(f"Reactor {p} (phi={phis[p]:.3f}) will not sustain a "
                      f"solution; treating it as extinguished (unburned).")
                fuel.TP = T_i, P_i
                fuel.set_equivalence_ratio(phis[p], X_fuel, X_air, basis="mole")
                reactors[p].phase.TPY = T_i, P_i, fuel.Y
                reactors[p].syncState()
                extinguished.append(int(p))
    # a reactor can also integrate without an error and still end up unburned
    for p, r in enumerate(reactors):
        if p not in extinguished and r.T < T_i + 200:
            print(f"Reactor {p} (phi={phis[p]:.3f}) ended unburned at {r.T:.0f} K.")
            extinguished.append(p)
    extinguished.sort()
    thermo_states["tres"] = [float(t) for t in tres_pz]
    thermo_states["extinguished_reactors"] = extinguished
    thermo_states["extinguished_mass_fraction"] = float(
        sum(mass_flow_fractions[p] for p in extinguished))
    # EI closure
    def find_EI(r, i, sp):
        # r.Y is indexed by species; component_index offsets by the reactor's
        # leading state components and would return the next species
        return r.Y[fuel.species_index(sp)] * mfs[i] * 1000 / (mdot_fuel * mass_flow_fractions[i])
    # record EI of CO and of NOx
    if "CO" in fuel.species_names:
        ei_co = []
        for i, r in enumerate(reactors):
            ei_co.append(float(find_EI(r, i, "CO")))
        thermo_states["EI_CO_pz"] = ei_co
    if "NO" and "NO2" in fuel.species_names:
        ei_nox = []
        for i, r in enumerate(reactors):
            # NOx is reported as NO2 (ICAO Annex 16 Vol. II), so NO is weighted up
            cei = find_EI(r, i, "NO") * NO_AS_NO2
            cei += find_EI(r, i, "NO2")
            ei_nox.append(float(cei))
        thermo_states["EI_NOx_pz"] = ei_nox
    # temperature distribution
    thermo_states["temperature_distribution"] = [float(r.T) for r in reactors]
    # mix together at constant enthalpy and pressure
    mds = numpy.zeros(fuel.n_species)
    enthalpy = 0
    for i, r in enumerate(reactors):
        mds += r.Y * mfs[i]
        enthalpy += r.phase.HP[0] * mfs[i]
        pressure = r.phase.HP[1]
    # unmixed primary air rejoins here
    fuel.TPX = T_i, P_i, X_air
    mds += fuel.Y * mdot_unmixed
    enthalpy += fuel.enthalpy_mass * mdot_unmixed
    mds = mds / mdot
    enthalpy /= mdot
    fuel.HPY = (enthalpy, pressure, mds)
    thermo_states["sz_init_phi"] = float(fuel.equivalence_ratio(X_fuel, X_air))
    print_state_TP(fuel.TP[0], fuel.TP[1], f"2pz:{thrust_level:0.2f}")
    thermo_states.get("T", []).append(f"{fuel.TP[0]:0.2f}")
    thermo_states.get("P", []).append(f"{fuel.TP[1]:0.2f}")
    # Instead of modeling as a PFR, converting dilution as a function of z
    # to dilution as a function of time
    # reactors
    fast_mixing = DilutionReactor(fuel, mdot=mdot*f_fm, beta_da=beta_da_fm, beta_mixing=beta_sa_fm,
                                  mixing_scale=l_sa_fm, total_length=L_sz, flow_area=A_sz/2,
                                  dilution_scale_start=l_das, dilution_scale_end=l_dae)
    slow_mixing = DilutionReactor(fuel, mdot=mdot*f_sm, beta_da=beta_da_sm, beta_mixing=beta_sa_sm,
                                  mixing_scale=l_sa_sm, total_length=L_sz, flow_area=A_sz/2,
                                  dilution_scale_start=l_das, dilution_scale_end=l_dae)
    # create dilution reservoir
    fuel.TPX = T_i, P_i, X_air
    # set needed dilution values
    for r in [fast_mixing, slow_mixing]:
        r.mass_fractions_air = fuel.Y
        r.partial_enthalpy_air = fuel.partial_molar_enthalpies * fuel.molecular_weights
        r.enthalpy_mass_air = fuel.enthalpy_mass
    # create network
    net = new_network([slow_mixing, fast_mixing], precon=False, hightol=False)
    net.initialize()
    # solution array for combustor
    if kwargs.get("output_mixing", False):
        fast_mixing_states = ct.SolutionArray(fast_mixing.phase, extra=["z", "mdot", "t", "phi"])
        slow_mixing_states = ct.SolutionArray(slow_mixing.phase, extra=["z", "mdot", "t", "phi"])
        while fast_mixing.zloc < L_sz or slow_mixing.zloc < L_sz:
            slow_mixing_states.append(slow_mixing.phase.state, z=slow_mixing.zloc, t=0.0, mdot=slow_mixing.mass_flow_rate, phi=slow_mixing.phase.equivalence_ratio(X_fuel, X_air))
            fast_mixing_states.append(fast_mixing.phase.state, z=fast_mixing.zloc, t=0.0, mdot=fast_mixing.mass_flow_rate, phi=fast_mixing.phase.equivalence_ratio(X_fuel, X_air))
            # take 10 steps before every record
            for i in range(50):
                net.step()
        # write last state
        slow_mixing_states.append(slow_mixing.phase.state, z=slow_mixing.zloc, t=0.0, mdot=slow_mixing.mass_flow_rate, phi=slow_mixing.phase.equivalence_ratio(X_fuel, X_air))
        fast_mixing_states.append(fast_mixing.phase.state, z=fast_mixing.zloc, t=0.0, mdot=fast_mixing.mass_flow_rate, phi=fast_mixing.phase.equivalence_ratio(X_fuel, X_air))
        # write out state and reformat
        fm5 = os.path.join(outdir, f"fast-mixing-states{name_id}.hdf5")
        fast_mixing_states.save(fm5, overwrite=True, name="thermo")
        reformat_hdf5(fm5)
        # write out state and reformat
        sm5 = os.path.join(outdir, f"slow-mixing-states{name_id}.hdf5")
        slow_mixing_states.save(sm5, overwrite=True, name="thermo")
        reformat_hdf5(sm5)
    else:
        while fast_mixing.zloc < L_sz or slow_mixing.zloc < L_sz:
            for i in range(10):
                net.step()
    # mix together at constant enthalpy and pressure
    zones = [slow_mixing, fast_mixing]
    mds = numpy.zeros(fuel.n_species)
    enthalpy = 0
    total_mdot = 0
    for i, r in enumerate(zones):
        total_mdot += r.mass_flow_rate
        mds += r.Y * r.mass_flow_rate
        enthalpy += r.phase.HP[0] * r.mass_flow_rate
        pressure = r.phase.HP[1]
    mds = mds / total_mdot
    enthalpy /= total_mdot
    fuel.HPY = (enthalpy, pressure, mds)
    print_state_TP(fuel.TP[0], fuel.TP[1], f"2sz:{thrust_level:0.2f}")
    thermo_states.get("T", []).append(f"{fuel.TP[0]:0.2f}")
    thermo_states.get("P", []).append(f"{fuel.TP[1]:0.2f}")
    thermo_states["mdot_out"] = float(slow_mixing.mass_flow_rate + fast_mixing.mass_flow_rate)
    # mass budget check: SZ outflow must equal the combustor air budget plus fuel
    mdot_budget = mdot_air * (f_air_pz + f_air_sa + f_air_da) + mdot_fuel
    budget_err = (thermo_states["mdot_out"] - mdot_budget) / mdot_budget
    thermo_states["mdot_budget_err"] = float(budget_err)
    if abs(budget_err) > 0.005:
        warnings.warn(f"SZ mass budget error {budget_err*100:.2f}% at TL {thrust_level:0.2f}")
    # make and return combustor reactor
    combustor = ct.IdealGasConstPressureMoleReactor(fuel)
    return combustor, thermo_states


def surrogate_selection(choice=0):
    if (choice == 0):
        xfuel = "N-C10H22:0.4267, I-C8H18:0.3302, C7H8:0.2431"
    elif (choice == 1):
        xfuel = "N-C12H26:0.303, C7H14:0.485, ebz:0.212"
    elif (choice == 2):
        xfuel = "N-C12H26:0.384, C7H14:0.234, N-C16H34:0.148, C7H8:0.234"
    elif (choice == 3):
        xfuel = "N-C12H26:0.290, N-C16H34:0.142, C7H8:0.249, DECALIN:0.319"
    elif (choice == 4):
        xfuel = "N-C12H26:0.371, I-C8H18:0.020, N-C16H34:0.206, C7H8:0.259, DECALIN:0.145"
    elif (choice == 5):
        xfuel = "N-C12H26:0.404, I-C8H18:0.295, ebz:0.073, pbz:0.228"
    # napthalene calc
    items = {}
    sumt = 0
    for fc in xfuel.split(", "):
        n,v = fc.split(":")
        items[n] = float(v)
        sumt += float(v)
    if not numpy.isclose((1-sumt), 0) and 1-sumt > 0:
        items["C10H8"] = 1-sumt
    return items


@click.command()
@click.option('--equiv_ratio', default=1.0, help='Equivalence ratio for the fuel')
@click.option("--farnesane", default=0.1, help="Farnesane blend percentage")
@click.option("--outdir", default=DATA_DIR, help="Output directory for data")
@click.option("--thrust", default=1.0, help="Percentage of thrust to use")
@click.option("--stime", default=0.0, help="Time of day in hours when the simulation is started")
@click.option("--latitude", default=0.0, help="Latitude in degrees for photolysis geometry")
@click.option("--longitude", default=0.0, help="Longitude in degrees for photolysis geometry")
@click.option("--start_day", default=0, help="Day of year the simulation starts")
@click.option("--altitude", default=None, type=float, help="Plume altitude in meters; defaults to the cycle deck altitude")
@click.option("--ndays", default=3, help="Days of long-term atmospheric integration")
@click.option("--fmodel", default=os.path.join(DATA_DIR, "combustor-nox.yaml"), help="Fuel model used")
@click.option("--amodel", default=os.path.join(DATA_DIR, "atmosphere.yaml"), help="Atmospheric model used")
@click.option("--restdir", default=None, help="Restart directory for atmospheric only simulation")
@click.option('--precon_off', default=False, is_flag=True, help='Turn off the preconditioner (on by default)')
@click.option('--npz', default=21, help='Number of reactors used in simulation')
@click.option('--hightol/--no-hightol', default=True, help='Use tight solver tolerances (rtol 1e-16 / atol 1e-20)')
@click.option('--nox', default=0.0, help='Atmospheric NOX injection percentage, make value -1 for equilibrium estimate.')
@click.option('--exit_hono', default=0.0, help='Fraction of engine-exit NO (mole basis) converted to HONO at the exit plane, NO + 0.5 H2O + 0.25 O2 -> HONO (mass-conserving). Sensitivity for the missing combustor HONO pathway; Tremmel-consistent range ~0.01-0.03.')
@click.option('--exit_oh', default=0.0, help='Engine-exit OH seeding in mole ppm, 0.5 H2O + 0.25 O2 -> OH (mass-conserving). Tremmel-inferred exit OH is a few ppm.')
@click.option('--h2o', default=0.0, help='Set air water content.')
@click.option('--name', default="", help='Append content to the name of files.')
@click.option('--pthermo', default=False, is_flag=True, help='Use PyCycle thermo data')
@click.option('--complex_ambient', default=False, is_flag=True, help='Use complex ambient estimation.')
@click.option('--entf', default=1.0, help='Entrainment rate scalar')
@click.option('--emodel', default="5B", help='Engine model, 7B or 5B')
@click.option('--total_phi', default=False, is_flag=True, help='Makes the specified equivalence ratio across the entire system, not the primary zone.')
@click.option('--surrogate', default=0, help='Number for surrogate fuel used.')
@click.option('--sulfur', default=0.0, help='Fuel sulfur in ppm by mass (Jet-A ~600); requires a sulfur-bearing fuel model.')
@click.option('--norun', default=False, is_flag=True, help='A testing flag to prevent full run.')
def run_combustor_atm_sim(equiv_ratio, farnesane, outdir, thrust, stime, latitude, longitude, start_day, altitude, ndays, fmodel, amodel, restdir, precon_off, npz, hightol, nox, exit_hono, exit_oh, h2o, name, pthermo, complex_ambient, entf, emodel, total_phi, surrogate, sulfur, norun):
    global PRECONDITIONED
    # both flags previously used `default=True, is_flag=True`, which click
    # evaluates to True whether or not the flag is passed
    PRECONDITIONED = not precon_off
    global HIGH_TOLERANCE
    HIGH_TOLERANCE = hightol
    global ENGINE_MODEL
    ENGINE_MODEL = emodel
    # set  a new entrainment rate scalar
    global ENTRAINMENT_FACTOR
    ENTRAINMENT_FACTOR = entf
    PlumeReactor.entrainment_scalar = entf
    # run combustor sim
    combustor_atm_sim(equiv_ratio, farnesane, outdir, stime=stime, latitude=latitude, longitude=longitude, start_day=start_day, altitude=altitude, ndays=ndays, fmodel=fmodel, amodel=amodel, thrust_level=thrust, restart_dir=restdir, npz=npz, nox=nox, exit_hono=exit_hono, exit_oh=exit_oh, h2o=h2o, name=name, pthermo=pthermo, complex_ambient=complex_ambient, total_phi=total_phi, surrogate=surrogate, sulfur=sulfur, norun=norun)

def get_complex_ambient_by_model(solobj, h2o=0.0):
    with open(os.path.join(DATA_DIR, "complex-ambient.yaml"), "r") as caf:
        ca_ppm = yaml.load(caf, Loader=yaml.SafeLoader)
    total = 0
    all_names = solobj.species_names
    dropped = [k for k in ca_ppm if k not in all_names]
    if dropped:
        print(f"complex-ambient species absent from {solobj.name or 'model'}: {dropped}")
    ca_ppm = dict(filter(lambda x: x[0] in all_names, ca_ppm.items()))
    for k, v in ca_ppm.items():
        ca_ppm[k] = float(v) / 1e6
    if h2o > 0:
        # explicit background humidity override (mole fraction, matches --h2o)
        ca_ppm["H2O"] = h2o
    total = sum(ca_ppm.values())
    ca_ppm["N2"] = 1 - total
    X_air = [f"{k}:{v}" for k, v in ca_ppm.items()]
    X_air = ", ".join(X_air)
    return X_air

def test_complex_ambient():
    # create path to models
    fuel_model = os.path.join(DATA_DIR, "combustor.yaml")
    # creation of fuel thermo object
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fuel = ct.Solution(fuel_model, name="combustor", transport_model=None)
    X_air = get_complex_ambient_by_model(fuel)

def combustor_atm_sim(equiv_ratio, farnesane, outdir, stime=0.0, latitude=0.0, longitude=0.0, start_day=0, altitude=None, ndays=3, fmodel=None, amodel=None, thrust_level=1.0, restart_dir=None, npz=21, nox=0.0, exit_hono=0.0, exit_oh=0.0, h2o=0.0, name="", pthermo=False, complex_ambient=False, entf=0, total_phi=False, surrogate=0, sulfur=0.0, norun=False):
    # parameters used in both cases
    if name:
        name = f"-{name}"
    states_file = os.path.join(outdir, f"thermo-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.yaml")
    thermo_states = {"farnesane": f"{farnesane:.2f}", "equivalence_ratio": f"{equiv_ratio:.1f}", "engine_model":ENGINE_MODEL, "entrainment_rate_scalar":ENTRAINMENT_FACTOR}
    # attempt to make directory
    try:
        os.mkdir(outdir)
    except:
        pass
    # create path to models
    fuel_model = os.path.join(DATA_DIR, "combustor.yaml") if fmodel is None else fmodel
    atms_model = os.path.join(DATA_DIR, "atmosphere.yaml") if amodel is None else amodel
    # creation of fuel thermo object
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        fuel = ct.Solution(fuel_model, name="combustor", transport_model=None)
        atms = PlumeSolution(atms_model, name="atmosphere", transport_model=None)
    # append appropriate directories
    sys.path.append(DATA_DIR)
    # create initial fuel setting
    X_fuel = surrogate_selection(surrogate)
    # adjust fuels for farnesane blend
    X_fuel = {k:v * (1-farnesane) for k,v in X_fuel.items()}
    # add farnesane blend
    Xfarne = 1 - numpy.sum([v for k,v in X_fuel.items()])
    if Xfarne > 0:
        X_fuel.update({"iC15H32": Xfarne})
    # fuel sulfur as an H2S carrier so in-engine S(IV)->S(VI) conversion is
    # resolved (sulfur given in ppm by mass of fuel; Jet-A typical ~600,
    # ASTM D1655 limit 3000)
    if sulfur > 0:
        if "H2S" not in fuel.species_names:
            raise ValueError("--sulfur requires a sulfur-bearing fuel model, "
                             "e.g. --fmodel combustor-sox-nox.yaml")
        mw = {sp: fuel.molecular_weights[fuel.species_index(sp)] for sp in X_fuel}
        M_fuel = sum(X_fuel[sp] * mw[sp] for sp in X_fuel)
        w_S = sulfur * 1e-6
        X_h2s = w_S * M_fuel / 32.06  # dilute: mol H2S per mol fuel mix
        X_fuel = {k: v * (1 - X_h2s) for k, v in X_fuel.items()}
        X_fuel["H2S"] = X_h2s
        thermo_states["fuel_S_ppm"] = float(sulfur)
    X_fuel = ", ".join([f"{k}:{v:.6f}" for k, v in X_fuel.items()])
    # combustor inlet air is always clean; the plume/entrainment background may
    # carry the Garmory trace composition (--complex_ambient), filtered against
    # the ATMOSPHERE species list so O3/CH4/SO2/HONO survive to the reservoir
    X_air = f"H2O: {h2o:.2f}, O2:0.2095, N2:0.7808"
    if complex_ambient:
        print("Using complex ambient configuration for the plume background...")
        X_air_plume = get_complex_ambient_by_model(atms, h2o=h2o)
    else:
        X_air_plume = X_air
    thermo_states["X_fuel"] = X_fuel
    thermo_states["X_air"] =  X_air
    thermo_states["X_air_plume"] = X_air_plume
    # design parameters: static ambient state (the deck's total conditions
    # Pt0/Tt0 previously used here overstate cruise ambient by ~26 K / ~50% P)
    p_atm = get_prop_by_thrust_level(thrust_level, "P0[kPa]") * 1000
    T_atm = get_prop_by_thrust_level(thrust_level, "T0[K]")
    print_state_TP(T_atm, p_atm, 0)
    thermo_states["T"] = [f"{T_atm:0.2f}"]
    thermo_states["P"] = [f"{p_atm:0.2f}"]
    # set initial conditions
    fuel.TPX = T_atm, p_atm, X_air
    atms.TPX = T_atm, p_atm, X_air_plume
    # setup air properties needed later
    air_state = atms.TPX
    air_enthalpy = atms.partial_molar_enthalpies
    air_cp = atms.partial_molar_cp
    # restart from existing combustor state to perturb atms only
    if restart_dir is None:
        # compression is achieved in data file during multizone-combustor run
        combustor, ____ = multizone_combustor(fuel, thrust_level, equiv_ratio, X_fuel, X_air, thermo_states=thermo_states, outdir=outdir, name_id=f"-{equiv_ratio:.1f}-{farnesane:.2f}{name}", n_pz=npz, use_total_equiv=total_phi, norun=norun)
        if norun:
            return
        # continue
        T2, p2 = combustor.phase.TP
        # get total moles for volume calculation
        Ntotal = numpy.sum(combustor.get_state()[1:fuel.n_species + 1])
        # use nozzle end conditions to back calculate state 3 and calculate T4
        A3 = numpy.pi * (get_prop_by_thrust_level(thrust_level, "D[in]") * 0.0254) ** 2 / 4
        A4 = numpy.pi * (get_prop_by_thrust_level(thrust_level, "ThroatDia[in]") * 0.0254) ** 2 / 4
        M4 = get_prop_by_thrust_level(thrust_level, "SecMach")
        p4 = p_atm
        # iteratively solve for pressure at 3 from choked nozzle and area ratio
        # to get temperature at 3 and then at 4
        M3 = 0.1 # initial guess
        gamma_old = 0
        gamma = fuel.cp_mole / (fuel.cp_mole - ct.gas_constant)
        while numpy.abs(gamma - gamma_old) > 1e-8:
            gmone = gamma - 1
            def machthree(x):
                numer = 1 + gmone / 2 * M4 * M4
                denom = 1 + gmone / 2 * x[0] * x[0]
                mach = A4 / A3 * M4 / ((numer / denom) ** ((gamma + 1) / (2 * gamma - 2)))
                return x[0] - mach
            M3 = fsolve(machthree, [M3])[0]
            # solve for pressure 3
            p3 = p4 / (((1 + gmone / 2 * M3 * M3) / (1 + gmone / 2 * M4 * M4)) ** (gamma / gmone))
            T3 = T2 * ((p3 / p2) ** (ct.gas_constant / fuel.cp_mole))
            # set new state and recalculate gamma
            fuel.TPY = T3, p3, combustor.Y
            gamma_old = gamma
            gamma = fuel.cp_mole / (fuel.cp_mole - ct.gas_constant)
        # print state at 3
        v3 = Ntotal * ct.gas_constant * T3 / p3
        print_state_TP(T3, p3, 3)
        print(f"M3: {M3}")
        T4 = T3 * (1 + gmone / 2 * (M3 ** 2)) / (1 + gmone / 2 * (M4 ** 2))
        v4 = Ntotal * ct.gas_constant * T4 / p4
        print_state_TP(T4, p4, 4)
        # fill thermo states
        thermo_states["T"].append(f"{T3:0.2f}")
        thermo_states["P"].append(f"{p3:0.2f}")
        thermo_states["T"].append(f"{T4:0.2f}")
        thermo_states["P"].append(f"{p4:0.2f}")
        thermo_states["M3"] = [f"{M3:0.2f}"]
        thermo_states["gamma"] = gamma
        # open model mapping
        mapfile = f'{os.path.basename(fmodel).split(".")[0]}_to_{os.path.basename(amodel).split(".")[0]}.yaml'
        mapfile = os.path.join(os.path.dirname(fmodel), mapfile)
        if not os.path.exists(mapfile):
            map_models_wrapped(fmodel, amodel)
        with open(mapfile, "r") as f:
            # BaseLoader keeps every scalar a string: SafeLoader (YAML 1.1)
            # parsed the unquoted `NO: NO` row as `False: False`, silently
            # dropping combustor NO from the plume handoff (bool is an int
            # subclass, so species_index(False) aliased species 0 instead of
            # raising) — this affected all fork-era campaign results
            mapping = yaml.load(f, Loader=yaml.BaseLoader)
        Y_mapped = numpy.zeros(atms.n_species)
        cstate = combustor.Y
        for csp, asp in mapping.items():
            Y_mapped[atms.species_index(asp)] = cstate[fuel.species_index(csp)]
        thermo_states["handoff_mass_fraction_sum"] = float(Y_mapped.sum())
    else:
        print("Restarting from existing combustor data")
        # load existing thermo states
        sf = os.path.join(restart_dir, os.path.basename(states_file))
        with open(sf, "r") as f:
            ydata = yaml.load(f, Loader=yaml.SafeLoader)
            thermo_states.update(ydata)
        # loading solution array
        rf = os.path.join(restart_dir, f"short-term-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.hdf5")
        short_data = h5py.File(rf, "r")
        T4 = short_data["T"][0]
        # same throat area as the fresh-run branch; a hardcoded 0.62 m diameter
        # here put restarted cases ~11% off the runs they are plotted against
        A4 = numpy.pi * (get_prop_by_thrust_level(thrust_level, "ThroatDia[in]") * 0.0254) ** 2 / 4
        M4 = get_prop_by_thrust_level(thrust_level, "SecMach")
        p4 = p_atm
        gamma = thermo_states.get("gamma", 1.4)
        Y_mapped = numpy.zeros(atms.n_species)
        for i in range(atms.n_species):
            Y_mapped[i] = short_data[f"Y_{atms.species_name(i)}"][0]
    # Use pycycle thermo conditions
    if pthermo:
        p4 = get_prop_by_thrust_level(thrust_level, "Pt5[kPa]") * 1000
        T4 = get_prop_by_thrust_level(thrust_level, "Tt5[K]")
    # relevant mach numbers
    thermo_states["M4"] = [f"{M4:0.2f}"]
    # inject nox or equilibrium estimate it
    if nox > 0:
        print(f"Injecting {nox} of NO2")
        Y_mapped[atms.species_index("NO2")] = nox
    elif nox == -1:
        nox_sp = ["NO", "NO2"]
        # reset fuel object
        P_i = get_prop_by_thrust_level(thrust_level, "Pt3[kPa]") * 1000
        T_i = get_prop_by_thrust_level(thrust_level, "Tt3[K]")
        fuel.TP = T_i, P_i
        fuel.set_equivalence_ratio(equiv_ratio, X_fuel, X_air, basis="mole")
        # create reactor
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fuel.equilibrate("HP")
        for nsp in nox_sp:
            print(f"Equilibrium estimate for {nsp}: {fuel.Y[fuel.species_index(nsp)]}")
            Y_mapped[atms.species_index(nsp)] = fuel.Y[fuel.species_index(nsp)]
    # engine-exit HONO/OH seeding (sensitivity for the missing combustor HONO
    # pathway; see Tremmel et al. 1998). Both conversions are exactly
    # mass-conserving: NO + 0.5 H2O + 0.25 O2 -> HONO and
    # 0.5 H2O + 0.25 O2 -> OH.
    if exit_hono > 0 or exit_oh > 0:
        w = {sp: atms.molecular_weights[atms.species_index(sp)]
             for sp in ("NO", "HONO", "OH", "H2O", "O2")}
        y_sum_before = Y_mapped.sum()
        if exit_hono > 0:
            dn = exit_hono * Y_mapped[atms.species_index("NO")] / w["NO"]
            Y_mapped[atms.species_index("NO")] -= dn * w["NO"]
            Y_mapped[atms.species_index("H2O")] -= 0.5 * dn * w["H2O"]
            Y_mapped[atms.species_index("O2")] -= 0.25 * dn * w["O2"]
            Y_mapped[atms.species_index("HONO")] += dn * w["HONO"]
            print(f"Seeded exit HONO: {exit_hono:.3f} of NO moles -> Y_HONO {dn * w['HONO']:.3e}")
        if exit_oh > 0:
            n_total = numpy.sum(Y_mapped / atms.molecular_weights)
            dn = exit_oh * 1e-6 * n_total
            Y_mapped[atms.species_index("H2O")] -= 0.5 * dn * w["H2O"]
            Y_mapped[atms.species_index("O2")] -= 0.25 * dn * w["O2"]
            Y_mapped[atms.species_index("OH")] += dn * w["OH"]
            print(f"Seeded exit OH: {exit_oh:.1f} ppm -> Y_OH {dn * w['OH']:.3e}")
        assert abs(Y_mapped.sum() - y_sum_before) < 1e-12, "seeding broke mass conservation"
        assert (Y_mapped[[atms.species_index(s) for s in ("H2O", "O2", "NO")]] >= 0).all(), "seeding drove a reactant negative"
        thermo_states["exit_seeding"] = {"exit_hono_frac": float(exit_hono), "exit_oh_ppm": float(exit_oh)}
    # create atmosphere reactor
    # photolysis geometry: default altitude comes from the cycle deck (meters)
    if altitude is None:
        altitude = float(get_prop_by_thrust_level(thrust_level, "Alt[ft]")) * 0.3048
    thermo_states["photolysis_geometry"] = {"latitude": float(latitude), "longitude": float(longitude),
                                            "start_day": int(start_day), "altitude_m": float(altitude),
                                            "start_time_h": float(stime)}
    atmosphere = PlumeReactor(atms, start_time=stime, latitude=latitude, longitude=longitude,
                              start_day=start_day, altitude=altitude)
    # set thermo object of atmospheric object and sync state
    atmosphere.phase.TPY = T4, p4, Y_mapped
    atmosphere.syncState()
    # set atmospheric quantities
    atmosphere.TX_air = [air_state[0],] + [x for x in air_state[2]]
    atmosphere.enthalpy_air = air_enthalpy
    atmosphere.cp_air = air_cp
    # setup mass flow from reservoir to atmosphere
    gc = 1 # 1 in SI system
    mdot = atmosphere.phase.density * A4 * M4 * numpy.sqrt(gamma * gc * 287 * T4)
    thermo_states["mdot_exhaust"] = float(mdot)
    # setup reactor network
    net = new_network([atmosphere], precon=True)
    # setup solution array
    short_states = ct.SolutionArray(atms, extra=["time", "moles", "mass", "volume"])
    failures = 0
    moles = numpy.sum(atmosphere.get_state()[1:])
    short_states.append(atmosphere.phase.state, time=net.time, moles=moles, mass=atmosphere.mass, volume=atmosphere.volume)
    long_states = ct.SolutionArray(atms, extra=["time", "moles", "mass", "volume"])
    # setup times to safely integrate too and store data for because storing mass model
    # species data is expensive
    # NOTE: the entrainment window differs by entrainment_scalar, so an --entf
    # sweep compares a 500 s window against the 10 s baseline window; the loop
    # exits early on temperature equilibrium either way, but stored sampling
    # differs between the two branches
    if not numpy.isclose(atmosphere.entrainment_scalar, 1.0):
        times = numpy.logspace(numpy.log10(1e-6), numpy.log10(500), 500)
    else:
        times = numpy.logspace(numpy.log10(1e-6), numpy.log10(10), 100)
    failed = False
    for t in times: #for t in steps:
        failures = 0
        t_target = t
        net.max_time_step = 0
        while net.time < t:
            try:
                print(f"Integrating atmosphere time, temp: {t_target, atmosphere.T}...")
                former_time = net.time
                net.advance(t_target)
                # reset targeted time and time step
                t_target = t
                failures = 0
                net.max_time_step = 0
                # append the state so last state is always available
                moles = numpy.sum(atmosphere.get_state()[1:atms.n_species + 1])
                short_states.append(atmosphere.phase.state, time=net.time, mass=atmosphere.mass, moles=moles, volume=atmosphere.volume)
                long_states.append(atmosphere.phase.state, time=net.time, mass=atmosphere.mass, moles=moles, volume=atmosphere.volume)
                # break if temperatures are close
                if check_entrainment_conditions(atmosphere):
                    print(f"Temperature equilibrium tolerance met, breaking...")
                    break
            except Exception as e:
                print(f"Failure {failures}: reducing max time step")
                # reset reactor and network
                atmosphere.phase.TDX = short_states[-1].TDX
                atmosphere.syncState()
                atmosphere.volume = short_states[-1].volume
                net.initial_time = former_time
                if net.max_time_step == 0:
                    net.max_time_step = 0.1
                else:
                    net.max_time_step = net.max_time_step / 10
                net.initialize()
                t_target = former_time + t_target * 0.01 # 1% of next target time
                failures += 1
                if failures >= 20:
                    failed = True
                    break
        if failed or check_entrainment_conditions(atmosphere):
            break
    print(f"Integrated atmosphere time, temp: {net.time, atmosphere.T}...")
    # append thermo state
    thermo_states["T"].append(f"{atmosphere.T:0.2f}")
    thermo_states["P"].append(f"{p4:0.2f}")
    print_state_TP(atmosphere.T, p4, 5)
    # longer time scale integration - turn off entrainment and energy
    atmosphere.entrainment = False
    atmosphere.energy_enabled = False
    atmosphere.no_change_species = ["H2O", "O2", "N2"]
    failures = 0
    # setup times to safely integrate too and store data for because storing mass model
    # species data is expensive
    ndays = int(ndays)
    times = numpy.linspace(net.time, ndays * 24 * 3600, 100)
    failed = False
    for t in times[1:]:
        failures = 0
        t_target = t
        net.max_time_step = 1000
        while net.time < t:
            try:
                print(f"Integrating atmosphere time (days), temp: {net.time / (3600 * 24), atmosphere.T}...")
                former_time = net.time
                net.advance(t_target)
                # reset targeted time and time step
                t_target = t
                failures = 0
                net.max_time_step = 1000
                # append the state so last state is always available
                moles = numpy.sum(atmosphere.get_state()[1:atms.n_species + 1])
                long_states.append(atmosphere.phase.state, time=net.time, mass=atmosphere.mass, moles=moles, volume=atmosphere.volume)
            except Exception as e:
                print(f"Failure {failures}: reducing max time step")
                # reset reactor and network
                atmosphere.phase.TDX = long_states[-1].TDX
                atmosphere.syncState()
                atmosphere.volume = long_states[-1].volume
                net.initial_time = former_time
                net.max_time_step = net.max_time_step / 10
                net.initialize()
                t_target = former_time + t_target * 0.01 # 1% of next target time
                failures += 1
                if failures >= 20:
                    failed = True
                    break
        if failed:
            break
    # write out thermo yaml
    with open(states_file, "w") as f:
        yaml.dump(thermo_states, f)
    # write out hdf5 data - short term
    try:
        ah5 = os.path.join(outdir, f"short-term-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.hdf5")
        short_states.save(ah5, overwrite=True, name="thermo", sub="data")
        reformat_hdf5(ah5)
    except Exception as e:
        os.remove(ah5)
        print(f"Failed to save {ah5}, writing to csv...")
        ah5 = os.path.join(outdir, f"short-term-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.csv")
        short_states.save(ah5, overwrite=True)
    # write out hdf5 data - longterm
    try:
        ah5 = os.path.join(outdir, f"long-term-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.hdf5")
        long_states.save(ah5, overwrite=True, name="thermo")
        reformat_hdf5(ah5)
    except Exception as e:
        os.remove(ah5)
        print(f"Failed to save {ah5}, writing to csv...")
        ah5 = os.path.join(outdir, f"long-term-states-{equiv_ratio:.1f}-{farnesane:.2f}{name}.csv")
        long_states.save(ah5, overwrite=True)

def check_entrainment_conditions(r):
    val = True
    for i, v in enumerate(r.TX_air[1:]):
        if v > 0:
            val = numpy.allclose(r.phase.X[i], v, rtol=1e-1) and val
    return numpy.isclose(r.T, r.TX_air[0], rtol=0.025) and val

def curve_fit_thrust_data(xval=0, mdot=1.086, test=False):
    with open(os.path.join(DATA_DIR, "thrust-data.csv"), "r")  as f:
        reader = csv.reader(f)
        next(reader)
        next(reader)
        data = list(map(lambda x: (float(x[0]), float(x[1])), reader))
    xd, yd = zip(*data) # thrust level, mfraction
    yd = numpy.array(yd) / numpy.amax(yd) * mdot
    def func(x, a, b):
        return a + b * numpy.log(x) + 0.103
    popt, pcov = curve_fit(func, xd, yd)
    if test:
        x = numpy.linspace(0.01, 1.0, 10)
        y = [func(xi, popt[0], popt[1]) for xi in x]
        plt.plot(x, y)
        plt.show()
        print(x, y)
    return func(xval, popt[0], popt[1])


if __name__ == "__main__":
    run_combustor_atm_sim()
