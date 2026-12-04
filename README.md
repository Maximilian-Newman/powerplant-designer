# Power Plant Designer
Power Plant Designer is a python library which allows you to analyze and optimize Brayton, Rankine, and combined Brayton-Rankine cycles to maximize efficiency.

## Supported features
- Intercoolers
- Reheaters
- Non-Isentropic Compressors & Turbines
- Regeneration (Brayton)
- 1 Closed Feedwater Heater (Rankine)
- True Combustion Analysis (Brayton, and not in reheat stages)
- Automatic optimization to maximize efficiency

## Usage

Because of the library's extensive usage of multiprocessing, you must put your entire program inside of an if \_\_name_\_ == "\_\_main_\_" block. Otherwise it will not work.

Also call pd.init() before using any functions from the library.

## Defining a System
The 'Cycle' Class is common for both Brayton and Rankine cycles. 

##### Cycle() takes 3 arguments:
- Number of compressors
- Number of turbines
- Working fluid
##### example:

    import powerplant_designer as pd
    cycle = pd.Cycle(1, 1, pd.mixture([["H2O", 1]]))

Multiple compressors should be used for adding intercoolers to the model.

Multiple turbines should be used for adding reheat stages or closed feedwater heaters.

Defining a mixture is done using  an array of chemical names and mass fractions. The fluid at any state in the cycle can be overridden after the cycle object is created.

For compressor and turbine isentropic efficiencies, assign values to the arrays

- cycle.compressorEfficiencies []
- cycle.turbineEfficiencies []

These should have a length corresponding to the number of turbines / compressors.
**Note**: These values can be overridden if states surrounding these turbines or compressors are already fully defined.

The cycle can be defined by setting parameters at different states within the cycle. The states are grouped in the following 'sets of states':

- cycle.preCompStates
- cycle.postCompStates
- cycle.preTurbStates
- cycle.postTurbStates

There are more states for finer control, but they are mostly handled automatically and don't need to be specified. The 4 sets above should be sufficient to add intercooling and reheat stages.

Each SetOfStates object contains 7 arrays which define a different property at each state within the set.

- **T** : Temperature in Kelvin
- **P** : Pressure in Pascals
- **v** : Specific Volume in m^3/kg
- **h** : Specific Enthalpy in J/kg
- **s** : Specific Entropy in J/kgK
- **X** : Quality
- fluid : an object of the mixture class

Leave any value you want to be calculated by the calculator as *None*

## Cycle Analysis

cycle.**solve_cp**() uses coolprop to calculate all of the unknown states that can be solved trivially from other known states.

cycle.**propagate_assuming_no_pressure_losses**() - should be self explanatory

In some circumstances solve_cp() and propagate_assuming_no_pressure_losses() may need to be called multiple times in a loop to calculate everything.

### Combustion

Combustion analysis is only supported in the main combustion chamber for Brayton cycles, and not in reheat stages. Reheat stages can be added, but must be modelled as using heat exchangers.

To model combustion, the following functions should be called:

cycle.**inject_fuel_after_compressor**(fuelMixture, fuelTotalMassFraction, fuelCompressorEfficiency)

- fuelMixture = a mixture object representing the fuel
- fuelTotalMassFraction = the mass fraction of fuelin the combustion chamber before combustion
- fuelCompressorEfficiency = The isentropic efficiency of the compressor that will compress fuel before injecting it into the combustion chamber (it is assumed that fuel is stored at 101325 Pa)

cycle.**combust**() - performs all the combustion analysis and updates internal states within the cycle object

### Closed Feedwater Heaters

There are multiple different ways to define a feedwater heater, based on requirements.
The following parameters are common to all methods:

- **turbineIndex** - index of the turbine after which the feedwater loop separates (ex: in a system with a reheater, 0 means before the reheater, and 1 means after the reheater)
- **removeReheater** - The model represents every break between turbines as a reheat stage. If you do not want a reheater immediately at the location where the feedwater loop separates, set this to True, otherwise set it to False to leave the reheater alone

cycle.**set_closed_feedwater_heater_from_fraction**(fraction, turbineIndex, removeReheater=True)
Specify the mass fraction that gets diverted to the feedwater heater

cycle.**set_closed_feedwater_heater_from_heat**(heat, turbineIndex, removeReheater=True)
Specify the heat transfer within the feedwater heater in J/kg (normalized using total cycle mass flow rate)

cycle.**set_closed_feedwater_heater_from_final_temp**(temp, turbineIndex, removeReheater=True)
Specify the temperature that the water gets heated to by the feedwater heater before entering the main boiler

cycle.**set_closed_feedwater_heater_from_temp_diff**(tempDiff, turbineIndex, removeReheater=True)
Specify the temperature difference across the feedwater heater's heat exchanger



## Combined Cycles

For a combined cycle, first define a brayton and rankine cycle separately using the method above

Then call system = pd.**CombinedBraytonRankineCycle**(brayton, rankine) to create a combined cycle object.

The 2 important parameters in this object are:

- system.**braytonFlowRate** - the relative flow rate through the brayton cycle compared to the rankine cycle
- system.**transferredHeat** - the heat transfer from the brayton cycle exhaust to the rankine cycle, normalized using the mass flow rate in the rankine cycle.


system.**add_brayton_cooling_states()** automatically calculates the required heat transfer required if the relative mass flow rate is already known and set

system.**adjust_brayton_flow_rate()** automatically sets both of the above parameters.


## Optimization
Documentation to be continued. Look at the examples and source code, it's not that complicated to figure out.
