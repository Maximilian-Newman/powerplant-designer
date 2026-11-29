if __name__ == "__main__":
    import powerplant_designer as pd
    pd.init()

    brayton = pd.load_cycle("cycles/regenerated brayton maxtemp 1500/dt 1.ppdc")
    rankine = pd.load_cycle("cycles/regenerated brayton maxtemp 1500/rankine t .ppdc")
    system = pd.CombinedBraytonRankineCycle(brayton, rankine)
    system.adjust_brayton_flow_rate(10, showGraph=True)
    #system.braytonFlowRate = 4.590877532958984 # 600 600 rankine
    #system.braytonFlowRate = 4.166891098022461 # 500 600 rankine
    #system.braytonFlowRate = 6.055363655090332 # 500 600 rankine with regenerated brayton
    #system.braytonFlowRate = 7.450455665588379 # 600 600 rankine with regenerated brayton
    #system.braytonFlowRate = 6.619271278381348 # 580 600 rankine with regenerated brayton
    #system.add_brayton_cooling_states()

    print("BRAYTON CYCLE:")
    system.brayton.print_all_states()
    print()
    print()
    print("RANKINE CYCLE:")
    system.rankine.print_all_states()
    print()
    print()
    print("COMBINED SYSTEM:")
    system.print_energy_calcs()

    #system.save("cycles/580 600 regen intercool.ppds")
    system.save("cycles/regenerated brayton maxtemp 1500/combined dt 1.ppds")

    system.transfer_th_diagram()
    system.brayton.mixture_pie_charts()
    pd.plt.pause(5)
    system.ts_diagram(True)
    system.ts_diagram()
    system.braytton.pv_diagram()
