if __name__ == "__main__":
    import powerplant_designer as pd
    from tkinter import filedialog
    pd.init()

    path = filedialog.askopenfilename(initialdir = __file__, filetypes=(("Power-Plant Designer Cycle", "*.ppds"),))
    system = pd.load_combined(path)
    
    system.print_everything()

    system.transfer_th_diagram()
    system.brayton.mixture_pie_charts()
    pd.plt.pause(5)
    system.ts_diagram(True)
    system.ts_diagram()
    system.rankine.ts_diagram(isRankine=True)
    system.brayton.ts_diagram()
    system.brayton.pv_diagram()
