if __name__ == "__main__":
    import powerplant_designer as pd
    pd.init()


    T1 = 674
    T2 = 676
    

    brayton = pd.load_cycle("cycles/regenerated brayton maxtemp 1500/dt 10.ppdc")

    rankine = pd.Cycle(1, 3, pd.Mixture([["H2O", 1]]))
    rankine.preCompStates.T = [273.15 + 40]
    rankine.preCompStates.X = [0]
    rankine.preTurbStates.T = [None, 600 + 273.15, None]
    
    rankine.turbineEfficiencies = [0.87, 0.87, 0.87]
    rankine.compressorEfficiencies = [0.85]
    
    rankine.propagate_assuming_no_pressure_losses()


    
    system = pd.CombinedBraytonRankineCycle(brayton, rankine)

    system.optimize_rankine_temp(T1, T2, 10, 0.9, feedwaterArgs=[10, 1, True])
    system.adjust_brayton_flow_rate(10, showGraph=True)







    system.print_everything()
    system.save("cycles/regenerated brayton maxtemp 1500/combined dt 10 v2.ppds")

    system.transfer_th_diagram()
    system.brayton.mixture_pie_charts()
    pd.plt.pause(5)
    system.ts_diagram(True)
    system.ts_diagram()
    system.brayton.pv_diagram()
