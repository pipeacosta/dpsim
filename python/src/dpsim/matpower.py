import pandas as pd
import numpy as np
import scipy.io
from enum import Enum
import dpsimpy
import copy


# define dpsimpy domains
class Domain(Enum):
    PF = 1
    SP = 2
    DP = 3
    EMT = 4
    DP3PH = 5


class GenModel(Enum):
    IDEAL_VOLTAGE_SOURCE = 1
    SG_TransientStability = 2
    SG_3ORDER_VBR = 3
    SG_4ORDER_VBR = 4
    SG_5ORDER_VBR = 5
    SG_6BORDER_VBR = 6
    # Converter-interfaced unit (PV, wind, battery, STATCOM) represented as an
    # ideal current injection fixed at its power-flow operating point. It has
    # no machine parameters; see Reader.set_converter_currents_from_powerflow.
    CURRENT_SOURCE = 7


# default multiplier for matpower data
w_mw = 1e-6
mw_w = 1e6
kv_v = 1e3


class Reader:

    def __init__(
        self, mpc_file_path, mpc_name="mpc", mpc_dyn_file_path=None, mpc_dyn_name="mpc"
    ):
        """
        Read input file (returns multidimensional dict)

        @param mpc_file_path: path to the mpc file containing the static data (normal mpc file)
        @param mpc_name: name of the struct inside of mpc_file_path
        @param mpc_dyn_file_path: Optional parameters, used for dynamic simulations in DPsim.
                                  Indicates the path to the dynamic mpc file containing the dynamic data
        @param mpc_dyn_name: name of the struct inside of mpc_dyn_file_path
        """
        self.mpc_raw = scipy.io.loadmat(mpc_file_path, simplify_cells=True)
        self.mpc_name = mpc_name

        self.dyn_data = False
        if mpc_dyn_file_path is not None:
            self.dyn_data = True
            self.mpc_raw_dyn = scipy.io.loadmat(mpc_dyn_file_path, simplify_cells=True)
            self.mpc_dyn_name = mpc_dyn_name

    def process_mpc(self, frequency, filter_out_of_service=False):
        """
        Process raw mpc data and create corresponding dataframes
        @param frequency: system frequency
        @param filter_out_of_service: if True, drop out-of-service generators/branches
                                      (status == 0) and isolated buses (type == 4)
                                      before building the dataframes used downstream
        """

        # System frequency (not included in mpc but needed for setting dpsimpy component parameters i.e inductances, capacitances ..)
        self.mpc_freq = frequency
        self.mpc_omega = 2 * np.pi * frequency

        # Base power (MVA)
        self.mpc_base_power_MVA = self.mpc_raw[self.mpc_name]["baseMVA"] * mw_w

        #### Busses #####
        mpc_bus_raw = self.mpc_raw[self.mpc_name]["bus"]
        bus_data_header = [
            "bus_i",
            "type",
            "Pd",
            "Qd",
            "Gs",
            "Bs",
            "area",
            "Vm",
            "Va",
            "baseKV",
            "zone",
            "Vmax",
            "Vmin",
        ]
        self.mpc_bus_data = pd.DataFrame(mpc_bus_raw, columns=bus_data_header)

        # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
        self.mpc_bus_data["bus_i"] = self.mpc_bus_data["bus_i"].astype(int)
        self.mpc_bus_data["type"] = self.mpc_bus_data["type"].astype(int)
        self.mpc_bus_data["area"] = self.mpc_bus_data["area"].astype(int)
        self.mpc_bus_data["zone"] = self.mpc_bus_data["zone"].astype(int)

        # remove isolated busses
        self.mpc_bus_data = self.mpc_bus_data[(self.mpc_bus_data["type"] != 4)]

        # # remove busses with Pd & Qd & Gs & Bs =0 ?
        # self.mpc_bus_data= self.mpc_bus_data[((self.mpc_bus_data['Pd'] !=0) | (self.mpc_bus_data['Qd'] !=0) | (self.mpc_bus_data['Gs'] !=0) | (self.mpc_bus_data['Bs'] !=0))]

        #### Generators #####
        mpc_gen_raw = self.mpc_raw[self.mpc_name]["gen"]
        mpc_gen_raw = np.asarray(mpc_gen_raw)

        gen_data_header = [
            "bus",
            "Pg",
            "Qg",
            "Qmax",
            "Qmin",
            "Vg",
            "mBase",
            "status",
            "Pmax",
            "Pmin",
            "Pc1",
            "Pc2",
            "Qc1min",
            "Qc1max",
            "Qc2min",
            "Qc2max",
            "ramp_agc",
            "ramp_10",
            "ramp_30",
            "ramp_q",
            "apf",
        ]

        if mpc_gen_raw.ndim == 1:
            mpc_gen_raw = mpc_gen_raw.reshape(1, -1)
        elif (
            mpc_gen_raw.ndim == 2
            and mpc_gen_raw.shape[0] == len(gen_data_header)
            and mpc_gen_raw.shape[1] == 1
        ):
            mpc_gen_raw = mpc_gen_raw.T

        self.mpc_gen_data = pd.DataFrame(mpc_gen_raw, columns=gen_data_header)

        # Row of the generator in the raw mpc.gen matrix. gen_dyn rows follow
        # the same order, so this pairs each generator with its dynamic data
        # even when several generators share a bus or rows are filtered out.
        self.mpc_gen_data["gen_idx"] = np.arange(len(self.mpc_gen_data))
        self.mpc_gen_count = len(self.mpc_gen_data)

        # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
        self.mpc_gen_data["bus"] = self.mpc_gen_data["bus"].astype(int)
        self.mpc_gen_data["status"] = self.mpc_gen_data["status"].astype(int)

        # drop offline generators, they must not inject power
        self.mpc_gen_data = self.mpc_gen_data[self.mpc_gen_data["status"] == 1]

        #### Branches #####
        # extract only first 13 columns since following columns include results
        mpc_branch_raw = self.mpc_raw[self.mpc_name]["branch"][:, :13]

        branch_data_header = [
            "fbus",
            "tbus",
            "r",
            "x",
            "b",
            "rateA",
            "rateB",
            "rateC",
            "ratio",
            "angle",
            "status",
            "angmin",
            "angmax",
        ]
        self.mpc_branch_data = pd.DataFrame(mpc_branch_raw, columns=branch_data_header)

        # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
        self.mpc_branch_data["fbus"] = self.mpc_branch_data["fbus"].astype(int)
        self.mpc_branch_data["tbus"] = self.mpc_branch_data["tbus"].astype(int)
        self.mpc_branch_data["status"] = self.mpc_branch_data["status"].astype(int)

        #### Additional fields: bus_names, bus_assets #####
        ## Obs.: not part of the original mpc format!
        self.mpc_bus_names_dict = dict()
        self.mpc_bus_assets_dict = dict()

        if "bus_names" in self.mpc_raw[self.mpc_name]:
            self.mpc_bus_names_dict = dict(
                zip(
                    self.mpc_bus_data["bus_i"], self.mpc_raw[self.mpc_name]["bus_names"]
                )
            )

        if "bus_assets" in self.mpc_raw[self.mpc_name]:
            self.mpc_bus_assets_dict = dict(
                zip(
                    self.mpc_bus_data["bus_i"],
                    self.mpc_raw[self.mpc_name]["bus_assets"],
                )
            )

        # Out-of-service generators/branches and isolated buses are excluded only
        # on request (opt-in), so grids relying on the previous always-included
        # behavior are unaffected. This must run after mpc_bus_names_dict/
        # mpc_bus_assets_dict are built above, since those zip bus_i positionally
        # against the raw (unfiltered) bus_names/bus_assets arrays.
        if filter_out_of_service:
            self.mpc_bus_data = self.mpc_bus_data[
                self.mpc_bus_data["type"] != 4
            ].reset_index(drop=True)
            self.mpc_gen_data = self.mpc_gen_data[
                self.mpc_gen_data["status"] == 1
            ].reset_index(drop=True)
            self.mpc_branch_data = self.mpc_branch_data[
                self.mpc_branch_data["status"] == 1
            ].reset_index(drop=True)

        #### TODO Generator costs ####

    def process_mpc_dyn(self):
        #### Dynamic generator data
        self.mpc_dyn_gen_data = None
        if "gen_dyn" in self.mpc_raw_dyn[self.mpc_dyn_name]:
            mpc_dyn_gen_data = self.mpc_raw_dyn[self.mpc_dyn_name]["gen_dyn"]
            mpc_dyn_gen_data = np.asarray(mpc_dyn_gen_data)

            dyn_gen_data_header = [
                "bus",
                "model",
                "BaseS",
                "H",
                "Ra",
                "Xl",
                "Td0_t",
                "Td0_s",
                "Tq0_t",
                "Tq0_s",
                "Xd",
                "Xd_t",
                "Xd_s",
                "Xq",
                "Xq_t",
                "Xq_s",
            ]

            if mpc_dyn_gen_data.ndim == 1:
                mpc_dyn_gen_data = mpc_dyn_gen_data.reshape(1, -1)
            elif (
                mpc_dyn_gen_data.ndim == 2
                and mpc_dyn_gen_data.shape[0] == len(dyn_gen_data_header)
                and mpc_dyn_gen_data.shape[1] == 1
            ):
                mpc_dyn_gen_data = mpc_dyn_gen_data.T

            self.mpc_dyn_gen_data = pd.DataFrame(
                mpc_dyn_gen_data, columns=dyn_gen_data_header
            )

            # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
            self.mpc_dyn_gen_data["bus"] = self.mpc_dyn_gen_data["bus"].astype(int)
            self.mpc_dyn_gen_data["model"] = self.mpc_dyn_gen_data["model"].astype(int)

        #### AVR data
        self.mpc_avr_data = None
        if "avr" in self.mpc_raw_dyn[self.mpc_dyn_name]:
            mpc_avr_data = self.mpc_raw_dyn[self.mpc_dyn_name]["avr"]
            avr_data_header = [
                "bus",
                "Aef",
                "Bef",
                "Ka",
                "Kef",
                "Kf",
                "Ta",
                "Tb",
                "Tc",
                "Tef",
                "Tf",
                "Tr",
                "Va_max",
                "Va_min",
            ]
            self.mpc_avr_data = pd.DataFrame(
                np.matrix(mpc_avr_data), columns=avr_data_header
            )

            # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
            self.mpc_avr_data["bus"] = self.mpc_avr_data["bus"].astype(int)

        #### PSS data
        self.mpc_pss_data = None
        if "pss" in self.mpc_raw_dyn[self.mpc_dyn_name]:
            mpc_pss_data = self.mpc_raw_dyn[self.mpc_dyn_name]["pss"]
            pss_data_header = [
                "bus",
                "Kw",
                "Tw",
                "T1",
                "T2",
                "T3",
                "T4",
                "Vs_max",
                "Vs_min",
            ]
            self.mpc_pss_data = pd.DataFrame(
                np.matrix(mpc_pss_data), columns=pss_data_header
            )

            # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
            self.mpc_pss_data["bus"] = self.mpc_pss_data["bus"].astype(int)

        #### TG data
        self.mpc_tg_data = None
        if "tg" in self.mpc_raw_dyn[self.mpc_dyn_name]:
            mpc_tg_data = self.mpc_raw_dyn[self.mpc_dyn_name]["tg"]
            tg_data_header = [
                "bus",
                "OmRef",
                "R",
                "Tmax",
                "Tmin",
                "Ts",
                "Tc",
                "T3",
                "T4",
                "T5",
            ]
            self.mpc_tg_data = pd.DataFrame(
                np.matrix(mpc_tg_data), columns=tg_data_header
            )

            # scipy.io.loadmat loads all matrix entries as double. Convert specific columns back to int
            self.mpc_tg_data["bus"] = self.mpc_tg_data["bus"].astype(int)

    def create_dpsim_objects(
        self,
        domain,
        frequency,
        log_level=dpsimpy.LogLevel.info,
        with_pss=True,
        with_avr=True,
        with_tg=True,
        filter_out_of_service=False,
        map_pq_bus_generators=True,
        generator_model=None,
    ):
        """
        Create dpsim objects with the data contained in the mpc files.
        The dpsim nodes are stored in the dict self.dpsimpy_busses_dict.
        All other components are stored in the dict self.dpsimpy_comp_dict

        @param domain: modeling domain (PF, SP, EMT, DP, or DP3PH)
        @param frequency: system frequency
        @param log_level: log level used by the dpsim objects
        @param filter_out_of_service: if True, exclude out-of-service
                                      generators/branches and isolated buses
                                      instead of instantiating them
        @param map_pq_bus_generators: whether generators sitting on a
               PQ-labeled bus (MatPAT export quirk) are mapped at all. Set to
               False to reproduce the original (pre-fix) behavior, where that
               generation is silently missing, for before/after comparison.
        @param generator_model: explicit generator model to use for dynamic
                                simulations. Use `GenModel` values or raw integer
                                values 1-6. It replaces the model of every
                                machine; generators marked as
                                GenModel.CURRENT_SOURCE (7) in gen_dyn stay
                                current sources. None uses the gen_dyn model
                                column.
        """
        self.log_level = log_level
        self.domain = domain
        self.map_pq_bus_generators = map_pq_bus_generators

        # process mpc files
        self.process_mpc(
            frequency=frequency, filter_out_of_service=filter_out_of_service
        )
        if self.dyn_data:
            self.process_mpc_dyn()

        # get the correct module to be used (dpsimpy.sp, dpsimpy.dp or dpsimpy.emt)
        self.dpsimpy_components = None
        if self.domain == Domain.PF or self.domain == Domain.SP:
            self.dpsimpy_components = dpsimpy.sp.ph1
            self.dpsimpy_components.SimNode = getattr(dpsimpy.sp, "SimNode")
            self.dpsimpy_components.Switch = getattr(dpsimpy.sp.ph1, "Switch")
        elif self.domain == Domain.DP:
            self.dpsimpy_components = dpsimpy.dp.ph1
            self.dpsimpy_components.SimNode = getattr(dpsimpy.dp, "SimNode")
            self.dpsimpy_components.Switch = getattr(dpsimpy.dp.ph1, "Switch")
        elif self.domain == Domain.DP3PH:
            self.dpsimpy_components = dpsimpy.dp.ph3
            self.dpsimpy_components.SimNode = getattr(dpsimpy.dp, "SimNode")
            self.dpsimpy_components.Switch = getattr(dpsimpy.dp.ph3, "Switch")
        elif self.domain == Domain.EMT:
            self.dpsimpy_components = dpsimpy.emt.ph3
            self.dpsimpy_components.SimNode = getattr(dpsimpy.emt, "SimNode")
            self.dpsimpy_components.Switch = getattr(dpsimpy.emt.ph3, "SeriesSwitch")
        else:
            raise Exception(
                "ERROR: domain {} is not supported in dpsimpy".format(self.domain)
            )

        # return values: nodes and components
        self.dpsimpy_busses_dict = {}
        self.dpsimpy_comp_dict = {}

        # initialize number of loads to 0
        self.loads_count = 0

        # initialize number of network injections to 0
        self.inj = 0

        # names of converters mapped as GenModel.CURRENT_SOURCE
        self.converter_sources = []

        for index, bus in self.mpc_bus_data.iterrows():
            # create dpsimpy nodes
            bus_index = str(
                self.mpc_bus_data.at[index, "bus_i"]
            )  # index: 0....N-1, bus_index: 1...N
            bus_assets = []
            bus_name = self.get_node_name(bus_index)  # bus_name="N"+bus_index
            if self.mpc_bus_assets_dict:
                if isinstance(self.mpc_bus_assets_dict[int(bus_index)], str):
                    bus_assets.append(self.mpc_bus_assets_dict[int(bus_index)])
                else:
                    bus_assets = list(self.mpc_bus_assets_dict[int(bus_index)])

            if self.domain in [Domain.EMT, Domain.DP3PH]:
                self.dpsimpy_busses_dict[bus_name] = self.dpsimpy_components.SimNode(
                    bus_name, dpsimpy.PhaseType.ABC
                )
            else:
                self.dpsimpy_busses_dict[bus_name] = self.dpsimpy_components.SimNode(
                    bus_name, dpsimpy.PhaseType.Single
                )

            # for each bus type create corresponding dpsimpy component
            # 1 = PQ, 2 = PV, 3 = ref, 4 = isolated
            bus_type = self.mpc_bus_data.at[index, "type"]

            # PQ busses
            if bus_type == 1:
                if not bus_assets:
                    # aggregated load
                    self.map_energy_consumer(
                        index, bus_index, bus_type=dpsimpy.PowerflowBusType.PQ
                    )

                else:
                    for i, comp in enumerate(bus_assets):
                        # WARN: now the loads are created and the first load is initialized with the total power P_d Q_d!!!!!!!!
                        if i == 0:
                            self.map_energy_consumer(
                                index,
                                bus_index,
                                load_name=comp,
                                bus_type=dpsimpy.PowerflowBusType.PQ,
                            )
                        else:
                            load_baseV = self.mpc_bus_data.at[index, "baseKV"] * kv_v
                            self.dpsimpy_comp_dict[comp] = [
                                self.dpsimpy_components.Load(comp, log_level)
                            ]
                            self.dpsimpy_comp_dict[comp][0].set_parameters(
                                0, 0, load_baseV
                            )
                            self.dpsimpy_comp_dict[comp].append(
                                [self.dpsimpy_busses_dict[bus_name]]
                            )

                # shunts
                self.map_shunt(index, bus_index)

                # MatPAT export quirk: generators are sometimes stored on a
                # bus labeled type 1 (PQ) even though they should be PV/VD.
                # Map them anyway or that generation silently disappears.
                if self.map_pq_bus_generators:
                    self.map_generators_at_bus(
                        index,
                        bus_index,
                        bus_type=dpsimpy.PowerflowBusType.PQ,
                        with_pss=with_pss,
                        with_tg=with_tg,
                        with_avr=with_avr,
                        model=generator_model,
                    )

            # Generators
            elif bus_type == 2:
                # map SG(s); a bus may have more than one physical generator
                self.map_generators_at_bus(
                    index,
                    bus_index,
                    bus_type=dpsimpy.PowerflowBusType.PV,
                    with_pss=with_pss,
                    with_tg=with_tg,
                    with_avr=with_avr,
                    model=generator_model,
                )

                # check if there is a load connected to PV bus (and create it)
                self.map_energy_consumer(
                    index, bus_index, bus_type=dpsimpy.PowerflowBusType.PV
                )

                # shunts
                self.map_shunt(index, bus_index)

            # Slack bus
            elif bus_type == 3:
                # The slack is the reference of the grid (in the hypower networks
                # the equivalent of the external grid), so it stays an ideal
                # NetworkInjection in every domain, whatever generator_model is.
                self.map_network_injection(index, bus_index)

                # check if there is a load connected to slack bus (and create it)
                self.map_energy_consumer(
                    index, bus_index, bus_type=dpsimpy.PowerflowBusType.VD
                )

                # shunts
                self.map_shunt(index, bus_index)

            # isolated
            elif bus_type == 4:
                print("Isolated bus type:" + bus_name)
            else:
                print("Bus type error")

        ### branches ####
        line_num = 0
        trafo_num = 0
        for index, branch in self.mpc_branch_data.iterrows():

            ### Distinction between lines and transformer is done now with the off nominal ratio.

            # get branch ratio
            branch_ratio = self.mpc_branch_data.at[index, "ratio"]

            # get matpower index
            fbus_index = self.mpc_branch_data.at[
                index, "fbus"
            ]  # matpower index 1 ... N
            tbus_index = self.mpc_branch_data.at[
                index, "tbus"
            ]  # matpower index 1 ... N

            # skip branches dangling from a bus removed as isolated (filter_out_of_service)
            if (
                self.get_node_name(fbus_index) not in self.dpsimpy_busses_dict
                or self.get_node_name(tbus_index) not in self.dpsimpy_busses_dict
            ):
                print(
                    "Skipping branch %s-%s: connects to a removed isolated bus"
                    % (fbus_index, tbus_index)
                )
                continue

            # get rows of interest
            tmp_fbus = self.mpc_bus_data.loc[self.mpc_bus_data["bus_i"] == fbus_index]
            tmp_tbus = self.mpc_bus_data.loc[self.mpc_bus_data["bus_i"] == tbus_index]

            # get base voltages
            fbus_baseV = (
                self.mpc_bus_data.at[tmp_fbus.first_valid_index(), "baseKV"] * kv_v
            )
            tbus_baseV = (
                self.mpc_bus_data.at[tmp_tbus.first_valid_index(), "baseKV"] * kv_v
            )

            # Lines
            ### In matpower, tap = 0 is used to indicate transmission line rather than transformer,
            ### i.e. mathematically equivalent to transformer with tap = 1). That means, that transformers
            ### with ratio=1 can be represented with tap = 0 so that we have to check also the base voltages
            if (branch_ratio == 0) and (fbus_baseV == tbus_baseV):
                line_num = line_num + 1
                line_name = "line%s_%s-%s" % (line_num, fbus_index, tbus_index)

                # get line parameters
                line_baseZ = tbus_baseV * tbus_baseV / (self.mpc_base_power_MVA)
                line_r = self.mpc_branch_data.at[index, "r"] * line_baseZ
                line_x = self.mpc_branch_data.at[index, "x"] * line_baseZ
                line_b = self.mpc_branch_data.at[index, "b"] / line_baseZ
                line_l = line_x / self.mpc_omega
                line_c = line_b / self.mpc_omega
                line_g = 0  # line conductance is not included in mpc

                # create dpsim object
                self.dpsimpy_comp_dict[line_name] = [
                    self.dpsimpy_components.PiLine(line_name, log_level)
                ]
                if self.domain in [Domain.EMT, Domain.DP3PH]:
                    self.dpsimpy_comp_dict[line_name][0].set_parameters(
                        dpsimpy.Math.single_phase_parameter_to_three_phase(line_r),
                        dpsimpy.Math.single_phase_parameter_to_three_phase(line_l),
                        dpsimpy.Math.single_phase_parameter_to_three_phase(line_c),
                        dpsimpy.Math.single_phase_parameter_to_three_phase(line_g),
                    )
                else:
                    self.dpsimpy_comp_dict[line_name][0].set_parameters(
                        line_r, line_l, line_c, line_g
                    )
                if self.domain == Domain.PF:
                    self.dpsimpy_comp_dict[line_name][0].set_base_voltage(tbus_baseV)

                # add connections
                self.dpsimpy_comp_dict[line_name].append(
                    [
                        self.dpsimpy_busses_dict[self.get_node_name(tbus_index)],
                        self.dpsimpy_busses_dict[self.get_node_name(fbus_index)],
                    ]
                )

            # Transformers
            else:
                # Primary side is fbus (fbus_baseV, primary_V)
                # Secondary side is tbus
                # In matpower impedaces are referred to tbus

                trafo_num = trafo_num + 1
                transf_name = "transformer%s_%s-%s" % (
                    trafo_num,
                    fbus_index,
                    tbus_index,
                )

                # ratio==0 means ratio==1
                if branch_ratio == 0:
                    branch_ratio = 1

                # TODO: For transformation of impedances a ratio with angle shift has to be used!
                transf_ratioAbs = branch_ratio * fbus_baseV / tbus_baseV

                # From MATPOWER-manual taps at “from” bus,  impedance at “to” bus,  i.e.  ifr=x=b= 0,tap=|Vf|/|Vt|
                # transform impedances to absolute values
                transf_baseZ = tbus_baseV * tbus_baseV / (self.mpc_base_power_MVA)

                # DPsim convention: impedance values must be referred to high voltage side (and base voltage set to higher voltage)
                if fbus_baseV > tbus_baseV:
                    # HV side is fbus_baseV
                    # impedances are referred to LV side --> change side
                    transf_baseV = fbus_baseV
                    transf_r = (
                        self.mpc_branch_data.at[index, "r"]
                        * (transf_ratioAbs**2)
                        * transf_baseZ
                    )
                    transf_x = (
                        self.mpc_branch_data.at[index, "x"]
                        * (transf_ratioAbs**2)
                        * transf_baseZ
                    )
                    transf_l = transf_x / self.mpc_omega
                else:
                    # HV side is tbus_baseV
                    transf_baseV = tbus_baseV
                    transf_r = (
                        self.mpc_branch_data.at[index, "r"]
                        * transf_baseZ
                        * (branch_ratio**2)
                    )
                    transf_x = (
                        self.mpc_branch_data.at[index, "x"]
                        * transf_baseZ
                        * (branch_ratio**2)
                    )
                    transf_l = transf_x / self.mpc_omega

                # create dpsim component
                trafo = self.dpsimpy_components.Transformer(transf_name, log_level)

                # If rated_power=0, we get NaN snubber admittances. Use the branch's own MVA
                # rating (rateA) so the snubber tracks the device; matpower uses rateA=0
                # for "unrated", so fall back to the system base only in that case.
                branch_rateA = self.mpc_branch_data.at[index, "rateA"] * mw_w
                rated_power = (
                    branch_rateA if branch_rateA > 0 else self.mpc_base_power_MVA
                )
                if self.domain in [Domain.EMT, Domain.DP3PH]:
                    trafo.set_parameters(
                        fbus_baseV,
                        tbus_baseV,
                        rated_power,
                        np.abs(transf_ratioAbs),
                        np.angle(transf_ratioAbs),
                        dpsimpy.Math.single_phase_parameter_to_three_phase(transf_r),
                        dpsimpy.Math.single_phase_parameter_to_three_phase(transf_l),
                    )
                else:
                    trafo.set_parameters(
                        fbus_baseV,
                        tbus_baseV,
                        rated_power,
                        np.abs(transf_ratioAbs),
                        np.angle(transf_ratioAbs),
                        transf_r,
                        transf_l,
                    )
                if self.domain == Domain.PF:
                    trafo.set_base_voltage(transf_baseV)
                self.dpsimpy_comp_dict[transf_name] = [trafo]

                # add connections
                self.dpsimpy_comp_dict[transf_name].append(
                    [
                        self.dpsimpy_busses_dict[self.get_node_name(fbus_index)],
                        self.dpsimpy_busses_dict[self.get_node_name(tbus_index)],
                    ]
                )

    def get_node_name(self, node_index):
        bus_name = ""
        if self.mpc_bus_names_dict:
            bus_name = self.mpc_bus_names_dict[int(node_index)]
        else:
            bus_name = "N" + str(node_index)

        return bus_name

    def map_generators_at_bus(
        self,
        index,
        bus_index,
        bus_type,
        with_pss=True,
        with_tg=True,
        with_avr=True,
        model=None,
    ):
        # A bus may carry more than one physical MATPOWER generator (e.g.
        # buses 921, 41826, 42002, 2065, 123499, 123520 in
        # Netzmodell_120_2037B_951). Map each as its own dpsim
        # SynchronGenerator component rather than aggregating them into one;
        # the PF solver already sums P/Q and Q-limits across every component
        # at a node (PFSolverPowerPolar.cpp), so this keeps each generator's
        # own rating and lets the solver do the aggregation.
        gen_rows = self.mpc_gen_data.loc[
            self.mpc_gen_data["bus"] == self.mpc_bus_data.at[index, "bus_i"]
        ]
        for i, (_, gen_row) in enumerate(gen_rows.iterrows()):
            gen_name = (
                "Gen_N" + str(bus_index)
                if i == 0
                else "Gen_N" + str(bus_index) + "_" + str(i)
            )
            self.map_synchronous_machine(
                index,
                bus_index,
                gen_row,
                gen_name,
                bus_type=bus_type,
                with_pss=with_pss,
                with_tg=with_tg,
                with_avr=with_avr,
                gen_model=model,
            )

    def map_synchronous_machine(
        self,
        index,
        bus_index,
        gen_row,
        gen_name,
        bus_type=dpsimpy.PowerflowBusType.PV,
        with_pss=True,
        with_tg=True,
        with_avr=True,
        gen_model=None,
    ):
        # gen_row is a single row of self.mpc_gen_data (one physical MATPOWER
        # generator). Multiple generators at the same bus are mapped as
        # separate dpsim SynchronGenerator components (see create_dpsim_objects),
        # each keeping its own rating; the PF solver already aggregates P/Q
        # and Q-limits across every component at a node (PFSolverPowerPolar.cpp),
        # so no aggregation is needed here.
        gen_baseS = gen_row["mBase"] * mw_w  # gen base MVA default is mpc.baseMVA
        gen_baseV = self.mpc_bus_data.at[index, "baseKV"] * kv_v  # gen base kV
        gen_v = gen_row["Vg"] * gen_baseV  # gen set point voltage (gen['Vg'] in p.u.)
        gen_p = gen_row["Pg"] * mw_w  # gen ini. active power (gen['Pg'] in MVA)
        gen_q = gen_row["Qg"] * mw_w  # gen ini. reactive power (gen['Qg'] in MVAr)
        gen_q_max = (
            gen_row["Qmax"] * mw_w
        )  # gen reactive power upper limit (gen['Qmax'] in MVAr)
        gen_q_min = (
            gen_row["Qmin"] * mw_w
        )  # gen reactive power lower limit (gen['Qmin'] in MVAr)

        gen = None
        if self.domain == Domain.PF:
            gen = self.dpsimpy_components.SynchronGenerator(gen_name, self.log_level)
            gen.set_parameters(
                gen_baseS,
                gen_baseV,
                gen_p,
                gen_v,
                bus_type,
                gen_q,
                q_limit_max=gen_q_max,
                q_limit_min=gen_q_min,
            )
            gen.set_base_voltage(gen_baseV)
            # SynchronGenerator::modifyPowerFlowBusType throws for PQ (not a
            # supported switch target); set_parameters already stored the PQ
            # bus type above, so the call is redundant here and must be
            # skipped rather than attempted.
            if bus_type != dpsimpy.PowerflowBusType.PQ:
                gen.modify_power_flow_bus_type(bus_type)
        else:
            # Dynamic data of the generator, if the file provides any. A
            # missing row is only an error when the model has to come from it.
            gen_dyn_row_idx = None
            gen_model_data = None
            if self.mpc_dyn_gen_data is not None:
                gen_dyn_row_idx = self.get_gen_dyn_row(gen_row, bus_index)
                if gen_dyn_row_idx is not None:
                    gen_model_data = self.mpc_dyn_gen_data["model"][gen_dyn_row_idx]

            # An explicit gen_model selects the machine model. Rows marked as
            # converters in gen_dyn stay converters, since they carry no
            # machine parameters.
            is_converter_row = (
                gen_model_data is not None
                and int(gen_model_data) == GenModel.CURRENT_SOURCE.value
            )
            if (gen_model is None and self.domain != Domain.DP3PH) or is_converter_row:
                if gen_model_data is None:
                    if self.mpc_dyn_gen_data is None:
                        raise ValueError(
                            "Dynamic-generator data is required unless an ideal "
                            "voltage source model is selected."
                        )
                    raise ValueError(f"No dynamic-generator data for bus {bus_index}.")

            try:
                if gen_model is not None and not isinstance(gen_model, GenModel):
                    gen_model = GenModel(int(gen_model))

                if gen_model is None and self.domain == Domain.DP3PH:
                    gen_model = GenModel.IDEAL_VOLTAGE_SOURCE
                elif gen_model is None or is_converter_row:
                    gen_model = GenModel(int(gen_model_data))
            except ValueError:
                raise Exception(
                    "Unrecognized generator model {} in dynamic data for bus {}."
                    " Supported models are: {}".format(
                        gen_model if gen_model is not None else int(gen_model_data),
                        bus_index,
                        [e.name + ": " + str(e.value) for e in GenModel],
                    )
                )

            if gen_model == GenModel.CURRENT_SOURCE:
                self.map_converter_current_source(gen_name, bus_index)
                return

            if gen_model == GenModel.IDEAL_VOLTAGE_SOURCE:
                if self.domain == Domain.DP3PH:
                    gen = self.dpsimpy_components.NetworkInjection(
                        gen_name, self.log_level
                    )
                    gen_v_ref = (
                        np.sqrt(2.0 / 3.0)
                        * gen_v
                        * np.exp(1j * np.deg2rad(self.mpc_bus_data.at[index, "Va"]))
                    )
                    gen.set_parameters(
                        dpsimpy.Math.single_phase_variable_to_three_phase(gen_v_ref)
                    )
                elif self.domain in [Domain.EMT, Domain.DP]:
                    if self.domain == Domain.EMT:
                        # An explicit ideal-generator selection is useful as a
                        # network-only baseline. Keep the source voltage at the
                        # MATPOWER setpoint and angle, using EMT's line-line RMS
                        # convention for NetworkInjection.
                        gen = self.dpsimpy_components.NetworkInjection(
                            gen_name, self.log_level
                        )
                        gen_v_ref = gen_v * np.exp(
                            1j * np.deg2rad(self.mpc_bus_data.at[index, "Va"])
                        )
                        gen.set_parameters(
                            dpsimpy.Math.single_phase_variable_to_three_phase(
                                gen_v_ref
                            ),
                            self.mpc_freq,
                        )
                    else:
                        gen = self.dpsimpy_components.SynchronGeneratorIdeal(
                            gen_name, self.log_level
                        )
                elif self.domain == Domain.SP:
                    raise Exception(
                        "Matpower reader does not support the generator model {} in the SP domain.".format(
                            gen_model.name + ": " + str(gen_model.value)
                            if isinstance(gen_model, GenModel)
                            else gen_model
                        )
                    )
            else:
                if self.mpc_dyn_gen_data is None:
                    raise ValueError(
                        f"Dynamic-generator data is required for bus {bus_index}."
                    )
                if gen_dyn_row_idx is None:
                    raise ValueError(f"No dynamic-generator data for bus {bus_index}.")
                gen_baseS = self.mpc_dyn_gen_data["BaseS"][gen_dyn_row_idx] * mw_w
                H = self.mpc_dyn_gen_data["H"][gen_dyn_row_idx]
                Ra = self.mpc_dyn_gen_data["Ra"][gen_dyn_row_idx]
                Ll = self.mpc_dyn_gen_data["Xl"][gen_dyn_row_idx]
                Td0_t = self.mpc_dyn_gen_data["Td0_t"][gen_dyn_row_idx]
                Td0_s = self.mpc_dyn_gen_data["Td0_s"][gen_dyn_row_idx]
                Tq0_t = self.mpc_dyn_gen_data["Tq0_t"][gen_dyn_row_idx]
                Tq0_s = self.mpc_dyn_gen_data["Tq0_s"][gen_dyn_row_idx]
                Ld = self.mpc_dyn_gen_data["Xd"][gen_dyn_row_idx]
                Ld_t = self.mpc_dyn_gen_data["Xd_t"][gen_dyn_row_idx]
                Ld_s = self.mpc_dyn_gen_data["Xd_s"][gen_dyn_row_idx]
                Lq = self.mpc_dyn_gen_data["Xq"][gen_dyn_row_idx]
                Lq_t = self.mpc_dyn_gen_data["Xq_t"][gen_dyn_row_idx]
                Lq_s = self.mpc_dyn_gen_data["Xq_s"][gen_dyn_row_idx]
                if self.domain == Domain.DP3PH:
                    if gen_model != GenModel.SG_4ORDER_VBR:
                        raise NotImplementedError(
                            "DP3Ph currently supports the fourth-order VBR "
                            "synchronous generator."
                        )
                    gen = self.dpsimpy_components.SynchronGenerator4OrderVBR(
                        gen_name, self.log_level
                    )
                    gen.set_parameters_operational_per_unit(
                        nom_power=gen_baseS,
                        nom_volt=gen_baseV,
                        nom_freq=self.mpc_freq,
                        pole_number=2,
                        nom_field_cur=1.0,
                        Rs=Ra,
                        Ld=Ld,
                        Lq=Lq,
                        Ld_t=Ld_t,
                        Lq_t=Lq_t,
                        Ll=Ll,
                        Td0_t=Td0_t,
                        Tq0_t=Tq0_t,
                        inertia=H,
                    )
                elif gen_model == GenModel.SG_TransientStability:
                    try:
                        gen = self.dpsimpy_components.SynchronGeneratorTrStab(
                            gen_name, self.log_level
                        )
                        gen.set_standard_parameters_PU(
                            nom_power=gen_baseS,
                            nom_volt=gen_baseV,
                            nom_freq=self.mpc_freq,
                            Xpd=Ld_t,
                            inertia=H,
                        )
                    except ValueError as e:
                        raise Exception(
                            "Matpower reader does not support the generator model {} in the {} domain.".format(
                                (
                                    gen_model.name + ": " + str(gen_model.value)
                                    if isinstance(gen_model, GenModel)
                                    else gen_model
                                ),
                                self.domain.name,
                            )
                        ) from e
                elif gen_model == GenModel.SG_3ORDER_VBR:
                    gen = self.dpsimpy_components.SynchronGenerator3OrderVBR(
                        gen_name, self.log_level
                    )
                    gen.set_operational_parameters_per_unit(
                        nom_power=gen_baseS,
                        nom_voltage=gen_baseV,
                        nom_frequency=self.mpc_freq,
                        H=H,
                        Ld=Ld,
                        Lq=Lq,
                        L0=Ll,
                        Ld_t=Ld_t,
                        Td0_t=Td0_t,
                    )
                elif gen_model == GenModel.SG_4ORDER_VBR:
                    gen = self.dpsimpy_components.SynchronGenerator4OrderVBR(
                        gen_name, self.log_level
                    )
                    gen.set_operational_parameters_per_unit(
                        nom_power=gen_baseS,
                        nom_voltage=gen_baseV,
                        nom_frequency=self.mpc_freq,
                        H=H,
                        Ld=Ld,
                        Lq=Lq,
                        L0=Ll,
                        Ld_t=Ld_t,
                        Lq_t=Lq_t,
                        Td0_t=Td0_t,
                        Tq0_t=Tq0_t,
                    )
                elif gen_model == GenModel.SG_5ORDER_VBR:
                    gen = self.dpsimpy_components.SynchronGenerator5OrderVBR(
                        gen_name, self.log_level
                    )
                    gen.set_operational_parameters_per_unit(
                        nom_power=gen_baseS,
                        nom_voltage=gen_baseV,
                        nom_frequency=self.mpc_freq,
                        H=H,
                        Ld=Ld,
                        Lq=Lq,
                        L0=Ll,
                        Ld_t=Ld_t,
                        Lq_t=Lq_t,
                        Td0_t=Td0_t,
                        Tq0_t=Tq0_t,
                        Ld_s=Ld_s,
                        Lq_s=Lq_s,
                        Td0_s=Td0_s,
                        Tq0_s=Tq0_s,
                        Taa=0,
                    )
                elif gen_model == GenModel.SG_6BORDER_VBR:
                    gen = self.dpsimpy_components.SynchronGenerator6bOrderVBR(
                        gen_name, self.log_level
                    )
                    gen.set_operational_parameters_per_unit(
                        nom_power=gen_baseS,
                        nom_voltage=gen_baseV,
                        nom_frequency=self.mpc_freq,
                        H=H,
                        Ld=Ld,
                        Lq=Lq,
                        L0=Ll,
                        Ld_t=Ld_t,
                        Lq_t=Lq_t,
                        Td0_t=Td0_t,
                        Tq0_t=Tq0_t,
                        Ld_s=Ld_s,
                        Lq_s=Lq_s,
                        Td0_s=Td0_s,
                        Tq0_s=Tq0_s,
                        Taa=0,
                    )

        #### SG controllers ####
        if self.domain != Domain.PF and gen_model != GenModel.IDEAL_VOLTAGE_SOURCE:
            # search for avr
            if with_avr:
                if (
                    self.mpc_avr_data is not None
                    and int(bus_index) in self.mpc_avr_data["bus"].tolist()
                ):
                    try:
                        avr_row_idx = self.mpc_avr_data.index[
                            self.mpc_avr_data["bus"] == int(bus_index)
                        ].tolist()[0]
                        exciter = dpsimpy.signal.ExciterDC1Simp(
                            "Exciter_Bus" + bus_index, self.log_level
                        )
                        exciter_parameters = dpsimpy.signal.ExciterDC1SimpParameters()
                        exciter_parameters.Ka = self.mpc_avr_data["Ka"][avr_row_idx]
                        exciter_parameters.Ta = self.mpc_avr_data["Ta"][avr_row_idx]
                        exciter_parameters.Kef = self.mpc_avr_data["Kef"][avr_row_idx]
                        exciter_parameters.Tef = self.mpc_avr_data["Tef"][avr_row_idx]
                        exciter_parameters.Kf = self.mpc_avr_data["Kf"][avr_row_idx]
                        exciter_parameters.Tf = self.mpc_avr_data["Tf"][avr_row_idx]
                        exciter_parameters.Tr = self.mpc_avr_data["Tr"][avr_row_idx]
                        exciter_parameters.Aef = self.mpc_avr_data["Aef"][avr_row_idx]
                        exciter_parameters.Bef = self.mpc_avr_data["Bef"][avr_row_idx]
                        exciter_parameters.MaxVa = self.mpc_avr_data["Va_max"][
                            avr_row_idx
                        ]
                        exciter_parameters.MinVa = self.mpc_avr_data["Va_min"][
                            avr_row_idx
                        ]
                        # exciter_parameters.Tb = self.mpc_avr_data['Tb'][avr_row_idx]
                        # exciter_parameters.Tc = self.mpc_avr_data['Tc'][avr_row_idx]
                        exciter.set_parameters(exciter_parameters)
                        gen.add_exciter(exciter)
                    except Exception as e:
                        print("ERROR: " + str(e))
                        raise Exception()

            # search for pss
            if with_pss:
                if (
                    self.mpc_pss_data is not None
                    and int(bus_index) in self.mpc_pss_data["bus"].tolist()
                ):
                    try:
                        pss_row_idx = self.mpc_pss_data.index[
                            self.mpc_pss_data["bus"] == int(bus_index)
                        ].tolist()[0]
                        pss = dpsimpy.signal.PSS1A(
                            "PSS_Bus" + bus_index, self.log_level
                        )
                        pss_parameters = dpsimpy.signal.PSS1AParameters()
                        pss_parameters.Kp = 0
                        pss_parameters.Kv = 0
                        pss_parameters.Kw = self.mpc_pss_data["Kw"][pss_row_idx]
                        pss_parameters.T1 = self.mpc_pss_data["T1"][pss_row_idx]
                        pss_parameters.T2 = self.mpc_pss_data["T2"][pss_row_idx]
                        pss_parameters.T3 = self.mpc_pss_data["T3"][pss_row_idx]
                        pss_parameters.T4 = self.mpc_pss_data["T4"][pss_row_idx]
                        pss_parameters.Vs_max = self.mpc_pss_data["Vs_max"][pss_row_idx]
                        pss_parameters.Vs_min = self.mpc_pss_data["Vs_min"][pss_row_idx]
                        pss_parameters.Tw = self.mpc_pss_data["Tw"][pss_row_idx]
                        pss.set_parameters(pss_parameters)
                        gen.add_pss(pss)
                    except Exception as e:
                        print("ERROR: " + str(e))
                        raise Exception()

            # search for turbine governors
            if with_tg:
                if (
                    self.mpc_tg_data is not None
                    and int(bus_index) in self.mpc_tg_data["bus"].tolist()
                ):
                    try:
                        tg_row_idx = self.mpc_tg_data.index[
                            self.mpc_tg_data["bus"] == int(bus_index)
                        ].tolist()[0]
                        governor = dpsimpy.signal.TurbineGovernorType1(
                            "TG_Bus" + bus_index, self.log_level
                        )
                        governor_parameters = (
                            dpsimpy.signal.TurbineGovernorType1Parameters()
                        )
                        # governor_parameters.OmRef"] = self.mpc_tg_data['OmRef'][tg_row_idx]
                        governor_parameters.OmRef = 1
                        governor_parameters.R = self.mpc_tg_data["R"][tg_row_idx]
                        governor_parameters.Tmax = self.mpc_tg_data["Tmax"][tg_row_idx]
                        governor_parameters.Tmin = self.mpc_tg_data["Tmin"][tg_row_idx]
                        governor_parameters.Ts = self.mpc_tg_data["Ts"][tg_row_idx]
                        governor_parameters.Tc = self.mpc_tg_data["Tc"][tg_row_idx]
                        governor_parameters.T3 = self.mpc_tg_data["T3"][tg_row_idx]
                        governor_parameters.T4 = self.mpc_tg_data["T4"][tg_row_idx]
                        governor_parameters.T5 = self.mpc_tg_data["T5"][tg_row_idx]
                        governor.set_parameters(governor_parameters)
                        gen.add_governor(governor)
                    except Exception as e:
                        print("ERROR: " + str(e))
                        raise Exception()

        #
        self.dpsimpy_comp_dict[gen_name] = [gen]
        self.dpsimpy_comp_dict[gen_name].append(
            [self.dpsimpy_busses_dict[self.get_node_name(bus_index)]]
        )  # [to bus]

    def get_gen_dyn_row(self, gen_row, bus_index):
        """Return the gen_dyn row index holding the dynamic data of gen_row.

        gen_dyn normally has one row per mpc.gen row, in the same order; then
        the generator's position in mpc.gen selects its row, so generators
        sharing a bus keep their own data. Older files with one row per bus
        fall back to the first row of the bus. Returns None if the bus has no
        row.
        """
        gen_idx = int(gen_row["gen_idx"])
        if len(
            self.mpc_dyn_gen_data
        ) == self.mpc_gen_count and self.mpc_dyn_gen_data.at[gen_idx, "bus"] == int(
            bus_index
        ):
            return gen_idx

        rows = self.mpc_dyn_gen_data.index[
            self.mpc_dyn_gen_data["bus"] == int(bus_index)
        ].tolist()
        return rows[0] if rows else None

    def map_converter_current_source(self, gen_name, bus_index):
        """Map a converter-interfaced generator to an ideal current injection.

        The source keeps the name of the PF generator. Its current is set from
        the PF operating point by set_converter_currents_from_powerflow(),
        which must be called after system.init_with_powerflow().
        """
        if self.domain not in [Domain.DP, Domain.EMT]:
            raise Exception(
                "GenModel.CURRENT_SOURCE is supported in DP and EMT only (got {}).".format(
                    self.domain.name
                )
            )

        bus_node = self.dpsimpy_busses_dict[self.get_node_name(bus_index)]
        source = self.dpsimpy_components.CurrentSource(gen_name, self.log_level)
        self.dpsimpy_comp_dict[gen_name] = [source]
        # Same orientation as the current sources of map_energy_consumer, so
        # the injection sign convention of the PF terminal power applies.
        if self.domain == Domain.DP:
            self.dpsimpy_comp_dict[gen_name].append(
                [bus_node, self.dpsimpy_components.SimNode.gnd]
            )
        else:
            self.dpsimpy_comp_dict[gen_name].append(
                [self.dpsimpy_components.SimNode.gnd, bus_node]
            )
        self.converter_sources.append(gen_name)

    def set_converter_currents_from_powerflow(self, system_pf):
        """Fix each converter current source at its PF injection.

        A current source reads its terminal power as consumption, S = V
        conj(I) with I drawn from the bus, so the terminal power of a
        converter must be its PF generation with the consumer sign. This sets
        it explicitly from the PF generator; the source then derives its
        current from it when the simulation initializes.
        init_with_powerflow() currently hands generator-named components the
        same value, so the call only pins it down.

        Call after system.init_with_powerflow(system_pf, domain) and before
        the simulation starts.

        @param system_pf: the solved power-flow SystemTopology
        @return: number of converter current sources set
        """
        for gen_name in self.converter_sources:
            power = system_pf.component(gen_name).get_apparent_power()
            self.system.component(gen_name).get_terminal(index=0).set_power(-power)
        return len(self.converter_sources)

    def map_energy_consumer(
        self, index, bus_index, load_name=None, bus_type=dpsimpy.PowerflowBusType.PQ
    ):
        # MATPOWER convention: positive Pd/Qd denotes demand. A negative Pd is
        # therefore an active-power injection (for example embedded generation),
        # not a passive load.
        load_p = self.mpc_bus_data.at[index, "Pd"] * mw_w
        load_q = self.mpc_bus_data.at[index, "Qd"] * mw_w

        # Do not create zero-power dynamic loads. Keep the historical PF behavior
        # for PQ buses because the PF topology is also used as the operating-point
        # source for dynamic initialization.
        if bus_type != dpsimpy.PowerflowBusType.PQ or self.domain != Domain.PF:
            if abs(load_p) < 1e-12 and abs(load_q) < 1e-12:
                return

        if load_name is None:
            # Use a deterministic physical identifier so the same MATPOWER load
            # has the same component name in PF, DP, SP and EMT topologies.
            # SystemTopology::initWithPowerflow() matches components by name when
            # transferring the solved operating point, so sequential load numbers
            # are unsafe when one domain skips zero-power loads.
            load_name = "Load_N{}".format(bus_index)

        load_baseV = self.mpc_bus_data.at[index, "baseKV"] * kv_v
        bus_node = self.dpsimpy_busses_dict[self.get_node_name(bus_index)]

        if self.domain == Domain.DP3PH:
            self.map_energy_consumer_dp3ph(
                bus_index,
                load_name,
                load_p,
                load_q,
                load_baseV,
                self.mpc_bus_data.at[index, "Vm"],
            )
            return

        # IMPORTANT: never map negative Pd to an EMT or DP RXLoad. RXLoad converts
        # the specified active power into an equivalent resistance. For Pd < 0 this
        # becomes a negative resistance and introduces an active unstable element
        # into the network.
        #
        # Preserve the MATPOWER injection instead with a current source.
        # No explicit current setpoint is assigned here: the source keeps the same
        # component name as the PF Load, so initWithPowerflow() can transfer the
        # solved PF terminal power and the CurrentSource can initialize its current
        # from that operating point. Qd is therefore preserved as part of the same
        # complex-power operating point.
        if self.domain in [Domain.EMT, Domain.DP] and load_p < 0.0:
            if not hasattr(self.dpsimpy_components, "CurrentSource"):
                raise RuntimeError(
                    "Negative MATPOWER Pd encountered at bus {} ({} MW), but "
                    "the {} CurrentSource model is unavailable. Refusing to map "
                    "the injection to RXLoad because that would create a negative "
                    "resistance.".format(bus_index, load_p * w_mw, self.domain.name)
                )

            source = self.dpsimpy_components.CurrentSource(load_name, self.log_level)
            self.dpsimpy_comp_dict[load_name] = [source]
            if self.domain == Domain.DP:
                self.dpsimpy_comp_dict[load_name].append(
                    [bus_node, self.dpsimpy_components.SimNode.gnd]
                )
            else:
                self.dpsimpy_comp_dict[load_name].append(
                    [self.dpsimpy_components.SimNode.gnd, bus_node]
                )
            return

        # Normal load mapping. Positive Pd remains unchanged from the original
        # importer behavior.
        load = None
        if self.domain in [Domain.PF, Domain.SP]:
            load = self.dpsimpy_components.Load(load_name, self.log_level)
        else:
            load = self.dpsimpy_components.RXLoad(load_name, self.log_level)

        if self.domain == Domain.EMT:
            # MATPOWER Pd/Qd are total balanced three-phase powers. RXLoad expects
            # one value per phase in the three-phase parameter matrix.
            load_p = dpsimpy.Math.single_phase_parameter_to_three_phase(load_p / 3)
            load_q = dpsimpy.Math.single_phase_parameter_to_three_phase(load_q / 3)
        load_voltage = load_baseV
        if self.domain == Domain.EMT:
            load_voltage *= self.mpc_bus_data.at[index, "Vm"]
        load.set_parameters(load_p, load_q, load_voltage)

        if self.domain == Domain.PF and bus_type == dpsimpy.PowerflowBusType.PQ:
            load.modify_power_flow_bus_type(bus_type)

        self.dpsimpy_comp_dict[load_name] = [load]
        self.dpsimpy_comp_dict[load_name].append([bus_node])  # [to bus]

    def map_energy_consumer_dp3ph(
        self, bus_index, load_name, active_power, reactive_power, base_voltage, vm_pu
    ):
        """Map a MATPOWER PQ load to balanced DP3Ph passive components."""
        omega = 2 * np.pi * self.mpc_freq
        phase_voltage_peak = vm_pu * base_voltage * np.sqrt(2.0 / 3.0)
        phase_parameter = dpsimpy.Math.single_phase_parameter_to_three_phase
        node = self.dpsimpy_busses_dict[self.get_node_name(bus_index)]

        if active_power > 0:
            resistance = dpsimpy.dp.ph3.Resistor(load_name + "_R", self.log_level)
            resistance.set_parameters(
                phase_parameter(1.5 * phase_voltage_peak**2 / active_power)
            )
            self.dpsimpy_comp_dict[load_name + "_R"] = [
                resistance,
                [node, dpsimpy.dp.SimNode.gnd],
            ]
        elif active_power < 0:
            raise ValueError(
                f"DP3PH reader cannot map negative active load at bus {bus_index}."
            )

        if reactive_power > 0:
            inductance = dpsimpy.dp.ph3.Inductor(load_name + "_L", self.log_level)
            inductance.set_parameters(
                phase_parameter(1.5 * phase_voltage_peak**2 / (omega * reactive_power))
            )
            self.dpsimpy_comp_dict[load_name + "_L"] = [
                inductance,
                [node, dpsimpy.dp.SimNode.gnd],
            ]
        elif reactive_power < 0:
            capacitance = dpsimpy.dp.ph3.Capacitor(load_name + "_C", self.log_level)
            capacitance.set_parameters(
                phase_parameter(-reactive_power / (1.5 * phase_voltage_peak**2 * omega))
            )
            self.dpsimpy_comp_dict[load_name + "_C"] = [
                capacitance,
                [node, dpsimpy.dp.SimNode.gnd],
            ]

    def map_shunt(self, index, bus_index):
        # Gs in Matpower represents the MW demanded at V = 1.0 p.u., Bs the MVAr injected at V = 1.0 p.u.

        # check if there is a shunt connected to this bus
        Gs = self.mpc_bus_data.at[index, "Gs"]
        Bs = self.mpc_bus_data.at[index, "Bs"]

        if (Gs == 0) and (Bs == 0):
            # no shunt connected to this bus
            return

        # get node base voltage
        bus_baseV = self.mpc_bus_data.at[index, "baseKV"] * kv_v

        # calculate equivalent conductance and susceptance
        # p = −gv2 --> g=-p/v2
        # q = bv2  --> b=q/v2
        gs = Gs * mw_w / (bus_baseV**2)
        bs = Bs * mw_w / (bus_baseV**2)

        # create dpsim component
        shunt = None
        if self.domain == Domain.PF:
            shunt_name = "Shunt_N" + bus_index
            shunt = self.dpsimpy_components.Shunt(shunt_name, self.log_level)
            shunt.set_parameters(gs, bs)
            shunt.set_base_voltage(bus_baseV)
            self.dpsimpy_comp_dict[shunt_name] = [shunt]
            self.dpsimpy_comp_dict[shunt_name].append(
                [self.dpsimpy_busses_dict[self.get_node_name(bus_index)]]
            )
        elif self.domain == Domain.DP3PH:
            phase_parameter = dpsimpy.Math.single_phase_parameter_to_three_phase
            node = self.dpsimpy_busses_dict[self.get_node_name(bus_index)]
            if gs != 0:
                shunt_res = self.dpsimpy_components.Resistor(
                    "Shunt_N" + bus_index + "_R", self.log_level
                )
                shunt_res.set_parameters(phase_parameter(1 / gs))
                self.dpsimpy_comp_dict["Shunt_N" + bus_index + "_R"] = [
                    shunt_res,
                    [node, dpsimpy.dp.SimNode.gnd],
                ]
            if bs > 0:
                shunt_cap = self.dpsimpy_components.Capacitor(
                    "Shunt_N" + bus_index + "_C", self.log_level
                )
                shunt_cap.set_parameters(
                    phase_parameter(bs / (2 * np.pi * self.mpc_freq))
                )
                self.dpsimpy_comp_dict["Shunt_N" + bus_index + "_C"] = [
                    shunt_cap,
                    [node, dpsimpy.dp.SimNode.gnd],
                ]
            elif bs < 0:
                shunt_ind = self.dpsimpy_components.Inductor(
                    "Shunt_N" + bus_index + "_L", self.log_level
                )
                shunt_ind.set_parameters(
                    phase_parameter(-1 / (2 * np.pi * self.mpc_freq * bs))
                )
                self.dpsimpy_comp_dict["Shunt_N" + bus_index + "_L"] = [
                    shunt_ind,
                    [node, dpsimpy.dp.SimNode.gnd],
                ]
        else:
            shunt_name = "Shunt_N" + bus_index
            shunt_res = self.dpsimpy_components.Shunt(shunt_name, self.log_level)
            shunt_res.set_parameters(gs, bs)
            self.dpsimpy_comp_dict[shunt_name] = [shunt_res]
            self.dpsimpy_comp_dict[shunt_name].append(
                [self.dpsimpy_busses_dict[self.get_node_name(bus_index)]]
            )

    def map_network_injection(self, index, bus_index):

        self.inj = self.inj + 1
        extnet_name = "extnet%s" % self.inj

        # relevant data from self.mpc_gen_data. Identification with bus number available in mpc_bus_data and mpc_gen_data
        extnet = self.mpc_gen_data.loc[
            self.mpc_gen_data["bus"] == self.mpc_bus_data.at[index, "bus_i"]
        ]
        extnet_baseV = self.mpc_bus_data.at[index, "baseKV"] * kv_v
        extnet_v = extnet["Vg"].values[0] * extnet_baseV
        if self.domain in [Domain.EMT, Domain.DP3PH]:
            # EMT voltage-source V_ref is line-line RMS and scales internally;
            # DP3Ph sources instead use phase-ground peak phasors.
            if self.domain == Domain.DP3PH:
                extnet_v *= np.sqrt(2.0 / 3.0)
            extnet_v = dpsimpy.Math.single_phase_variable_to_three_phase(extnet_v)

        self.dpsimpy_comp_dict[extnet_name] = [
            self.dpsimpy_components.NetworkInjection(extnet_name, self.log_level)
        ]
        if self.domain == Domain.EMT:
            self.dpsimpy_comp_dict[extnet_name][0].set_parameters(
                extnet_v, self.mpc_freq
            )
        elif self.domain in [Domain.SP, Domain.DP]:
            self.dpsimpy_comp_dict[extnet_name][0].set_parameters(
                complex(extnet_v), 0.0
            )
        else:
            self.dpsimpy_comp_dict[extnet_name][0].set_parameters(extnet_v)
        if self.domain == Domain.PF:
            self.dpsimpy_comp_dict[extnet_name][0].set_base_voltage(extnet_baseV)
            self.dpsimpy_comp_dict[extnet_name][0].modify_power_flow_bus_type(
                dpsimpy.PowerflowBusType.VD
            )

        # add connections
        self.dpsimpy_comp_dict[extnet_name].append(
            [self.dpsimpy_busses_dict[self.get_node_name(bus_index)]]
        )  # [to bus]

    def create_dpsim_topology(self):
        system_comp = []
        system_nodes = []

        self.system = None
        for key, value in self.dpsimpy_comp_dict.items():
            dpsim_component = value[0]
            connection_nodes = value[1]
            dpsim_component.connect(connection_nodes)

            system_comp.append(dpsim_component)

            for n in connection_nodes:
                if n in system_nodes:
                    continue
                else:
                    system_nodes.append(n)

        self.system = dpsimpy.SystemTopology(self.mpc_freq, system_nodes, system_comp)

    def set_load_impedances_from_powerflow(self):
        """Re-parametrize dynamic SP/DP loads at their solved PF voltage.

        MATPOWER Pd/Qd are constant-power demands, while the dynamic SP Load
        and DP RXLoad are constant-impedance models with R = V^2 / P and
        X = V^2 / Q. map_energy_consumer() uses the bus base voltage for V, so
        a load at a bus that solved at 1.1 pu draws 1.21 * Pd at t = 0 and the
        dynamic simulation does not start at the PF operating point.

        Call this after system.init_with_powerflow(system_pf, domain). It
        reuses each load's P/Q and replaces the nominal voltage with the
        magnitude of the initial voltage copied from the PF solution, so every
        load draws exactly its MATPOWER Pd/Qd at t = 0.

        @return: number of re-parametrized loads
        """
        if self.domain not in [Domain.SP, Domain.DP]:
            raise NotImplementedError(
                "set_load_impedances_from_powerflow() supports SP and DP only "
                "(got {}).".format(self.domain.name)
            )

        load_types = tuple(
            getattr(self.dpsimpy_components, name)
            for name in ("Load", "RXLoad")
            if hasattr(self.dpsimpy_components, name)
        )

        count = 0
        for comp_name, comp_entry in self.dpsimpy_comp_dict.items():
            comp = comp_entry[0]
            if not isinstance(comp, load_types):
                continue

            node = comp_entry[1][0]
            v_pf = abs(complex(node.initial_single_voltage()))
            if v_pf <= 0.0:
                raise RuntimeError(
                    "Load {} at node {} has no PF initial voltage. Call "
                    "init_with_powerflow() first.".format(comp_name, node.name())
                )

            comp.set_parameters(comp.attr("P").get(), comp.attr("Q").get(), v_pf)
            count += 1

        return count

    def create_cosim_topologies(self, cosim_params):
        topologies = []
        for topologie_idx in range(cosim_params["number_topologies"]):
            dpsimpy.Logger.set_log_dir(
                "logs/" + cosim_params["sim_names"][topologie_idx]
            )

            system_comp = []
            system_nodes = []
            eq_component = None
            split_node_added = False

            # self.system.multiply(1)
            # num_subnets = self.system.check_topology_subnets()
            # assert(num_subnets == 2)

            for key, value in self.dpsimpy_comp_dict.items():
                dpsim_component = value[0]
                connection_nodes = value[1]

                # check if this component should be added to this topology
                belong_to_topology = True
                for node in connection_nodes:
                    # check if node is in node list
                    if node.name() not in cosim_params["nodes"][topologie_idx]:
                        belong_to_topology = False
                if not belong_to_topology:
                    continue

                # add component to component list
                system_comp.append(dpsim_component)

                # add node to node list
                for node in connection_nodes:
                    if (
                        cosim_params["split_node"] == node.name()
                    ) and not split_node_added:
                        # print('Here the split node, which must be deep copied')

                        if self.domain == Domain.EMT:
                            # intf_node = self.dpsimpy_components.SimNode(node.name(), dpsimpy.PhaseType.ABC)
                            # intf_node.set_initial_voltage(node.attr('voltage_init').get())
                            intf_node = copy.deepcopy(node)
                            # intf_node = node.clone()
                        else:
                            intf_node = self.dpsimpy_components.SimNode(
                                node.name(), dpsimpy.PhaseType.Single
                            )

                        system_nodes.append(intf_node)
                        split_node_added = True

                    else:
                        if node in system_nodes:
                            continue
                        else:
                            system_nodes.append(node)

                # check if component is connected to split_node
                if eq_component is None:
                    for node in connection_nodes:
                        if cosim_params["split_node"] == node.name():
                            # add voltage/current source
                            eq_component = None
                            if cosim_params["eq_component"][topologie_idx] == "VS":
                                eq_component = self.dpsimpy_components.VoltageSource(
                                    "VS_" + node.name(), self.log_level
                                )
                            elif cosim_params["eq_component"][topologie_idx] == "CS":
                                eq_component = self.dpsimpy_components.CurrentSource(
                                    "CS_" + node.name(), self.log_level
                                )
                            eq_component.connect(
                                [self.dpsimpy_components.SimNode.gnd, intf_node]
                            )
                            # eq_component.connect([self.dpsimpy_components.SimNode.gnd, node])
                            print(
                                "Added "
                                + cosim_params["eq_component"][topologie_idx]
                                + " to topology "
                                + str(topologie_idx)
                            )
                            system_comp.append(eq_component)

            topologies.append(
                dpsimpy.SystemTopology(self.mpc_freq, system_nodes, system_comp)
            )

        return topologies

    def load_mpc(
        self,
        frequency=60,
        domain=Domain.PF,
        with_pss=True,
        with_avr=True,
        with_tg=True,
        filter_out_of_service=False,
        map_pq_bus_generators=True,
        log_level=dpsimpy.LogLevel.info,
    ):
        """
        Read mpc files and create DPsim topology

        @param frequency: system frequency
        @param domain: domain to be used in DPsim
        @param filter_out_of_service: if True, exclude out-of-service
                                      generators/branches and isolated buses
                                      instead of instantiating them
        @param map_pq_bus_generators: see create_dpsim_objects
        """
        self.create_dpsim_objects(
            domain=domain,
            frequency=frequency,
            with_pss=with_pss,
            with_avr=with_avr,
            with_tg=with_tg,
            filter_out_of_service=filter_out_of_service,
            map_pq_bus_generators=map_pq_bus_generators,
            generator_model=None,
            log_level=log_level,
        )
        self.create_dpsim_topology()

        return self.system

    def init_from_pf_results(self):
        """
        This function use the results stored in the busses of the mpc files to init
        the node voltages a the power of synchronous generators
        It can be used to inizialize dynamic simulations
        """
        for index, bus in self.mpc_bus_data.iterrows():
            bus_index = str(
                self.mpc_bus_data.at[index, "bus_i"]
            )  # index: 0....N-1, bus_index: 1...N
            node_name = self.get_node_name(bus_index)  # nonde_name="N" + bus_index

            # get node voltage
            voltage_mag = self.mpc_bus_data.at[index, "Vm"]
            voltage_angle = self.mpc_bus_data.at[index, "Va"] * np.pi / 180
            base_voltage = self.mpc_bus_data.at[index, "baseKV"]
            voltage_complex = (
                kv_v
                * base_voltage
                * voltage_mag
                * complex(np.cos(voltage_angle), np.sin(voltage_angle))
            )

            # search node in dpsim topology and set the initial voltage
            dpsim_node = self.system.node(node_name)
            dpsim_node.set_initial_voltage(voltage_complex)

        # initialize SG
        for index, gen in self.mpc_gen_data.iterrows():
            # get generator name in dpsim
            bus_index = self.mpc_gen_data.at[index, "bus"]
            gen_name = "Gen_N" + str(bus_index)

            # get active and reactive power
            active_power = self.mpc_gen_data.at[index, "Pg"]
            reactive_power = self.mpc_gen_data.at[index, "Qg"]
            base_power = self.mpc_gen_data.at[index, "BaseS"]
            complex_power = mw_w * complex(active_power, reactive_power)

            # set terminal power of generator in dpsim
            self.system.component(gen_name).get_terminal(index=0).set_power(
                -complex_power
            )

    def get_pf_results(self, decimals=5, gen_load_format=False):
        """
        @param gen_load_format: if True, report Generation and Load P/Q as
               separate columns (MultiIndex: Bus/Voltage/Generation/Load),
               matching the convention used to report DPsim's own solved S
               per node (net injection attributed entirely to "Generation"
               at a bus with an online generator, entirely to "Load"
               otherwise). If False (default), report a single net P/Q
               column per bus.
        """
        if gen_load_format:
            pf_results = pd.DataFrame(
                columns=pd.MultiIndex.from_tuples(
                    [
                        ("Bus", "#"),
                        ("Voltage", "Mag(pu)"),
                        ("Voltage", "Ang(deg)"),
                        ("Generation", "P (MW)"),
                        ("Generation", "Q (MVAr)"),
                        ("Load", "P (MW)"),
                        ("Load", "Q (MVAr)"),
                    ]
                )
            )
        else:
            pf_results = pd.DataFrame(
                columns=["Bus", "Vm [pu]", "Va [°]", "P [MW]", "Q [MVAr]"]
            )

        for i in range(self.mpc_bus_data.shape[0]):
            node_name = "N" + str(self.mpc_bus_data["bus_i"][i])  # ex. N5

            p_gen = 0
            q_gen = 0
            # if PV or Slack bus --> add gen power
            gen_data = self.mpc_gen_data.loc[
                self.mpc_gen_data["bus"] == self.mpc_bus_data.at[i, "bus_i"]
            ]
            is_gen_bus = gen_data.shape[0] > 0
            if is_gen_bus:
                # sum across all online generators at this bus, not just the first
                p_gen = gen_data["Pg"].sum()
                q_gen = gen_data["Qg"].sum()

            net_p = round(
                p_gen
                - self.mpc_bus_data["Pd"][i]
                - self.mpc_bus_data["Gs"][i] * (self.mpc_bus_data["Vm"][i] ** 2),
                decimals,
            )
            net_q = round(
                q_gen
                - self.mpc_bus_data["Qd"][i]
                + self.mpc_bus_data["Bs"][i] * (self.mpc_bus_data["Vm"][i] ** 2),
                decimals,
            )

            if gen_load_format:
                pf_results.loc[i] = [
                    node_name,
                    round(self.mpc_bus_data["Vm"][i], decimals),
                    round(self.mpc_bus_data["Va"][i], decimals),
                    net_p if is_gen_bus else 0.0,
                    net_q if is_gen_bus else 0.0,
                    0.0 if is_gen_bus else -net_p,
                    0.0 if is_gen_bus else -net_q,
                ]
            else:
                pf_results.loc[i] = (
                    [node_name]
                    + [round(self.mpc_bus_data["Vm"][i], decimals)]
                    + [round(self.mpc_bus_data["Va"][i], decimals)]
                    + [net_p]
                    + [net_q]
                )

        return pf_results

    def add_3ph_faut(self, node_name, switch_closed=1e-3, switch_open=1e18):
        sw = None
        if self.domain == Domain.PF:
            raise Exception("Faults can only be used for dynamic simulations!")

        fault_name = "Fault_" + node_name
        sw = self.dpsimpy_components.Switch(fault_name, self.log_level)
        sw.set_parameters(switch_open, switch_closed)
        sw.open()
        self.dpsimpy_comp_dict[fault_name] = [sw]
        self.dpsimpy_comp_dict[fault_name].append(
            [self.dpsimpy_components.SimNode.gnd, self.dpsimpy_busses_dict[node_name]]
        )

        return sw
