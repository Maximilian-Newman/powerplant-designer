# Power Plant Designer
Power Plant Designer is a python library which allows you to analyze and optimize Brayton, Rankine, and combined -Brayton-Rankine cycles to maximize efficiency.

## Supported features
- Intercoolers
- Reheaters
- Non-Isentropic Compressors & Turbines
- Regeneration (Brayton)
- 1 Closed Feedwater Heater (Rankine)
- True Combustion Analysis (Brayton, and not in reheat stages)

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


Documentation to be continued. Look at the examples and source code, it's not that complicated to figure out.
