if __name__ == "__main__":
    import powerplant_designer as pd
    from tkinter import filedialog
    pd.init()

    braytons = []
    name = filedialog.askopenfilename(initialdir = __file__, filetypes=(("Power-Plant Designer Cycle", "*.ppdc"),))
    labels = []
    while name != ():
        print(name)
        braytons.append(pd.load_cycle(name))
        labels.append(name[name.rfind("/")+1:])
        name = filedialog.askopenfilename(initialdir = __file__, filetypes=(("Power-Plant Designer Cycle", "*.ppdc"),))

    TS = braytons[0].ts_diagram(label=labels[0])
    PV = braytons[0].pv_diagram(label=labels[0])

    for i in range(1, len(braytons)):
        braytons[i].ts_diagram(label=labels[i], ax=TS)
        braytons[i].pv_diagram(label=labels[i], ax=PV)
        pd.plt.pause(5)
