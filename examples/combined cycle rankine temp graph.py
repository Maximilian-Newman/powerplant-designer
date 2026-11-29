if __name__ == "__main__":
    import powerplant_designer as pd
    pd.init()

    brayton = pd.load_cycle("cycles/regenerated brayton maxtemp 1500/dt 10.ppdc")

    rankine = pd.Cycle(1, 3, pd.Mixture([["H2O", 1]]))
    rankine.preCompStates.T = [273.15 + 40]
    rankine.preCompStates.X = [0]
    rankine.preTurbStates.T = [600 + 273.15, 600 + 273.15, None]
    
    rankine.turbineEfficiencies = [0.87, 0.87, 0.87]
    rankine.compressorEfficiencies = [0.85]
    rankine.propagate_assuming_no_pressure_losses()

    
    system = pd.CombinedBraytonRankineCycle(brayton, rankine)

    #pd.graph_combined_fuel_efficiency_vs_rankine_temperature(system, 10, 0.9, feedwaterArgs=[10, 1, True], numPoints=20)
    pd.graph_combined_fuel_efficiency_vs_rankine_temperature(system, 10, 0.9, feedwaterArgs=[10, 1, True], T1=674, T2=676, numPoints=4)
