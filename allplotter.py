"""
TODO
----
freq. response calculations
refresh lines without refreshing whole plot
"""
import pandas as pd
import numpy as np
import math
import os
import csv
import locale
from matplotlib import pyplot as plt
from matplotlib.ticker import AutoMinorLocator, MaxNLocator
from scipy.interpolate import make_interp_spline, BSpline, PchipInterpolator #interpolation
from scipy.optimize import brentq
from tkinter import *
from tkinter import ttk, filedialog, messagebox
from PIL import Image, ImageTk
from matplotlib.figure import Figure
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg

DEBUG = 0
DEFAULT_VALVE = 'E88CC'
DEFAULT_VSUPPLY = 265
DEFAULT_Ra = 33000
DEFAULT_Rk = 470
DEFAULT_INPUTSIGNAL = 2000
DEFAULT_XMAX = 300
DEFAULT_YMAX = 10
DEFAULT_RL = 1000000
DEFAULT_CO = 22
#DEFAULT_CK = 1
DEFAULT_RG = 68000
#DEFAULT_CF = 0

class mclass:
    def __init__(self,  window):
        self.window = window
        self.fig = Figure(figsize=(11,8))
        self.ax = self.fig.add_subplot(111)

        # read valve specs and grid lines from csv
        self.read_valvedata()
        self.read_valvespecs()

        # build UI
        window.columnconfigure(0, weight=1)
        window.columnconfigure(1, weight=1)
        window.columnconfigure(2, weight=3)
        window.columnconfigure(3, weight=1)
        window.columnconfigure(4, weight=1)

        # title
        self.title = Label(window, text='andmarti Load Line Plotter', fg='#1C5AAC', font=('Courier New', 24, 'bold'))
        self.title.grid(row=0, column=0, columnspan=5, padx=10, sticky=N)

        # circuit
        io = Image.open('images/circuit.jpg')
        self.img = ImageTk.PhotoImage(io)
        self.circuit = Label(window, image=self.img)
        self.circuit.grid(row=6, column=2, rowspan=10, sticky=N)

        # plot
        self.canvas = FigureCanvasTkAgg(self.fig, master=self.window)
        self.canvas.get_tk_widget().grid(row=1, column=4, rowspan=44, columnspan=3, sticky=W, padx=0, pady=0)
        self.canvas.mpl_connect('motion_notify_event', self.motion_hover)
        self.canvas.mpl_connect('figure_leave_event', self.hide_hover)

        # values next to the mouse. It is a label over the plot, so moving the mouse
        # doesn't redraw the plot, and it is not included in the exported image
        self.lbl_hover = Label(self.canvas.get_tk_widget(), font=('Courier New', 11, 'bold'), fg='red', bg='white',
                               justify=LEFT, borderwidth=1, relief='solid', padx=4, pady=2)
        # dashed lines from the mouse to both axes, also drawn over the plot
        self.hover_lines = [self.canvas.get_tk_widget().create_line(0, 0, 0, 0, fill='red', dash=(4, 4), state='hidden') for i in range(2)]
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7, alpha=0.5)
        self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center', labelpad=20)
        self.ax.set_xlabel('Va, V', fontsize=16, loc='center',  labelpad=20)

        # valve
        self.lbl_valve = Label(window, text="VALVE", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_valve.grid(row=1, column=0, sticky=W, padx=50, pady=5)
        self.str_valve = StringVar()
        self.str_valve.set(DEFAULT_VALVE)
        self.cmb_valve = ttk.Combobox(window, values=self.df['valve'].drop_duplicates().values.tolist(), textvariable=self.str_valve, font=('Courier New', 12), width=20, height=20)
        self.cmb_valve['state'] = 'readonly'
        self.cmb_valve.grid(row=1, column=1, columnspan=2, sticky=W, padx=5, pady=5)
        self.cmb_valve.bind('<<ComboboxSelected>>', self.valve_changed)

        # Vs
        self.lbl_supply = Label(window, text="Vsupply (B+), V", font=('Courier New', 12), background=self.window['bg'], width=20, anchor='w')
        self.lbl_supply.grid(row=2, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_supply = StringVar()
        self.str_supply.set(DEFAULT_VSUPPLY)
        self.etr_supply = Entry(window, textvariable=self.str_supply, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_supply.grid(row=2, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Ra = Label(window, text="Ra, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Ra.grid(row=3, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Ra = StringVar()
        self.str_Ra.set(DEFAULT_Ra)
        self.etr_Ra = Entry(window, textvariable=self.str_Ra, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Ra.grid(row=3, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Rk = Label(window, text="Rk, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Rk.grid(row=4, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Rk = StringVar()
        self.str_Rk.set(DEFAULT_Rk)
        self.etr_Rk = Entry(window, textvariable=self.str_Rk, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Rk.grid(row=4, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Vq = Label(window, text="Vak (Vq), V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vq.grid(row=5, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vq = StringVar()
        self.lbl_Vqval = Label(window, textvariable=self.str_Vq, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vqval.grid(row=5, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # anode to ground: what a multimeter reads
        self.lbl_Vag = Label(window, text="Va to ground, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vag.grid(row=6, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vag = StringVar()
        self.lbl_Vagval = Label(window, textvariable=self.str_Vag, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vagval.grid(row=6, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Iq = Label(window, text="Iq, mA", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Iq.grid(row=7, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Iq = StringVar()
        self.lbl_Iqval = Label(window, textvariable=self.str_Iq, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Iqval.grid(row=7, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Vgk = Label(window, text="Vgk, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Vgk.grid(row=8, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Vgk = StringVar()
        self.lbl_Vgkval = Label(window, textvariable=self.str_Vgk, font=('Courier New', 12), width=15, anchor="w")
        self.lbl_Vgkval.grid(row=8, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Xmax = Label(window, text="Xmax, V", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Xmax.grid(row=9, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Xmax = StringVar()
        self.str_Xmax.set(DEFAULT_XMAX)
        self.etr_Xmax = Entry(window, textvariable=self.str_Xmax, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Xmax.grid(row=9, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_Ymax = Label(window, text="Ymax, mA", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_Ymax.grid(row=10, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_Ymax = StringVar()
        self.str_Ymax.set(DEFAULT_YMAX)
        self.etr_Ymax = Entry(window, textvariable=self.str_Ymax, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_Ymax.grid(row=10, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_ck = Label(window, text="Ck, uF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_ck.grid(row=11, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_ck = StringVar()
        #self.str_ck.set(DEFAULT_CK)
        self.etr_ck = Entry(window, textvariable=self.str_ck, font=('Courier New', 12), width=15)
        self.etr_ck.grid(row=11, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        self.lbl_rl = Label(window, text="Rl, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_rl.grid(row=12, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_rl = StringVar()
        self.str_rl.set(DEFAULT_RL)
        self.etr_rl = Entry(window, textvariable=self.str_rl, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_rl.grid(row=12, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # input signal
        self.lbl_inputsignal = Label(window, text="input signal, mVpp", font=('Courier New', 12), background=self.window['bg'], width=18)
        self.lbl_inputsignal.grid(row=13, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_inputsignal = StringVar()
        self.str_inputsignal.set(DEFAULT_INPUTSIGNAL)
        self.etr_inputsignal = Entry(window, textvariable=self.str_inputsignal, font=('Courier New', 12), width=15, background='misty rose')
        self.etr_inputsignal.grid(row=13, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Rg
        self.lbl_rg = Label(window, text="Rg, ohms", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_rg.grid(row=14, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_rg = StringVar()
        self.str_rg.set(DEFAULT_RG)
        self.etr_rg = Entry(window, textvariable=self.str_rg, font=('Courier New', 12), width=15)
        self.etr_rg.grid(row=14, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Co
        self.lbl_co = Label(window, text="Co, nF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_co.grid(row=15, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_co = StringVar()
        self.str_co.set(DEFAULT_CO)
        self.etr_co = Entry(window, textvariable=self.str_co, font=('Courier New', 12), width=15)
        self.etr_co.grid(row=15, column=1, rowspan=1, sticky=W, padx=2, pady=5)

        # Cf
        self.lbl_cf = Label(window, text="Cf, pF", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_cf.grid(row=16, column=0, rowspan=1, sticky=W, padx=50, pady=5)
        self.str_cf = StringVar()
        #self.str_cf.set(DEFAULT_CF)
        self.etr_cf = Entry(window, textvariable=self.str_cf, font=('Courier New', 12), width=15)
        self.etr_cf.grid(row=16, column=1, rowspan=1, sticky=W, padx=2, pady=5)


        # bottom frame
        fm = Frame(window)

        # cathode loadline check
        self.lbl_cathodeloadline = Label(fm, text="Cathode loadline", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_cathodeloadline.grid(row = 0, column = 0, pady=0, sticky='w')
        self.chk_cathodeloadline_var = IntVar()
        self.chk_cathodeloadline = Checkbutton(fm, variable=self.chk_cathodeloadline_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_cathodeloadline_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_cathodeloadline.select()
        self.chk_cathodeloadline.grid(row = 0, column = 1, columnspan=1, sticky='W')

        # input signal swing check
        self.lbl_input_signal_swing = Label(fm, text="input signal swing", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_input_signal_swing.grid(row = 1, column = 0, pady=0, sticky='w')
        self.chk_input_signal_swing_var = IntVar()
        self.chk_input_signal_swing = Checkbutton(fm, variable=self.chk_input_signal_swing_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_input_signal_swing_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_input_signal_swing.select()
        self.chk_input_signal_swing.grid(row = 1, column = 1, columnspan=1, sticky='W')

        # interpolation check
        self.lbl_showinterpolation = Label(fm, text="Show interpolation", font=('Courier New', 12), background=self.window['bg'])
        self.lbl_showinterpolation.grid(row = 2, column = 0, pady=0, sticky='w')
        self.chk_showinterpolation_var = IntVar()
        self.chk_showinterpolation = Checkbutton(fm, variable=self.chk_showinterpolation_var, onvalue = 1, offvalue = 0, height=1, font=('Courier New', 12),
                                               command=self.chk_showinterpolation_click, background=self.window['bg'], width=1, anchor="w")
        self.chk_showinterpolation.grid(row = 2, column = 1, columnspan=1, sticky='W')

        # valve specs label
        self.str_specs = StringVar()
        self.str_specs.set("Specs: ")
        self.lbl_specs = Label(fm, textvariable=self.str_specs, font=('Courier New', 12), background=self.window['bg'])
        self.lbl_specs.grid(row = 3, column = 0, columnspan=62, sticky='W')

        # calculations label
        self.str_calculations = StringVar()
        self.str_calculations.set("Calculations: ")
        self.lbl_calculations = Label(fm, textvariable=self.str_calculations, font=('Courier New', 12),  fg='green', background=self.window['bg'])
        self.lbl_calculations.grid(row = 4, column = 0, columnspan=62, sticky='W')

        # cutoff frequencies label
        self.str_cutoff = StringVar()
        self.lbl_cutoff = Label(fm, textvariable=self.str_cutoff, font=('Courier New', 12),  fg='green', background=self.window['bg'])
        self.lbl_cutoff.grid(row = 5, column = 0, columnspan=62, sticky='W')

        # cursor position
        self.txt_coordinates = Text(fm, bd=0, bg=window['bg'], fg='red', height=1, wrap="none", state="normal", font=('Courier New', 12), background=self.window['bg'])
        self.txt_coordinates.grid(row = 2, column = 2, columnspan=50, padx=40, sticky='W')
        self.txt_coordinates.config(highlightthickness = 0, borderwidth=0)
        self.txt_coordinates.config(state=DISABLED)

        fm.grid(row=45, column=0, padx=2, pady=0, columnspan=10, sticky='W')

        #BUTTONS
        fmbut = Frame(window)
        self.button_quit = Button(fmbut, text="QUIT", command=self.quit, font=('Courier New', 12))
        self.button_quit.grid(row=0, column=0, padx=10)
        self.button_start = Button(fmbut, text="PLOT", command=self.change_state, font=('Courier New', 12))
        self.button_start.grid(row=0, column=1, padx=10)
        self.button_clear = Button(fmbut, text="CLEAR", command=self.clear_chart, font=('Courier New', 12), state='normal')
        self.button_clear.grid(row=0, column=2, padx=10)
        self.but_export = Button(fmbut, text="EXPORT", command=self.export, font=('Courier New', 12))
        self.but_export.grid(row=0, column=3, padx=10)
        fmbut.grid(row=20, column=0, padx=50, pady=0, columnspan=5, sticky='W')

        # bind focus out events
        self.etr_Xmax.bind("<FocusOut>", self.parameters_changed)
        self.etr_Ra.bind("<FocusOut>", self.parameters_changed)
        self.etr_supply.bind("<FocusOut>", self.parameters_changed)
        self.etr_Rk.bind("<FocusOut>", self.parameters_changed)
        self.etr_Ymax.bind("<FocusOut>", self.parameters_changed)
        self.etr_rl.bind("<FocusOut>", self.parameters_changed)
        self.etr_ck.bind("<FocusOut>", self.parameters_changed)
        self.etr_inputsignal.bind("<FocusOut>", self.parameters_changed)
        self.etr_Xmax.bind("<Return>", self.parameters_changed)
        self.etr_Ra.bind("<Return>", self.parameters_changed)
        self.etr_supply.bind("<Return>", self.parameters_changed)
        self.etr_Rk.bind("<Return>", self.parameters_changed)
        self.etr_Ymax.bind("<Return>", self.parameters_changed)
        self.etr_rl.bind("<Return>", self.parameters_changed)
        self.etr_ck.bind("<Return>", self.parameters_changed)
        self.etr_inputsignal.bind("<Return>", self.parameters_changed)
        self.etr_co.bind("<FocusOut>", self.parameters_changed)
        self.etr_cf.bind("<FocusOut>", self.parameters_changed)
        self.etr_rg.bind("<FocusOut>", self.parameters_changed)
        self.etr_co.bind("<Return>", self.parameters_changed)
        self.etr_cf.bind("<Return>", self.parameters_changed)
        self.etr_rg.bind("<Return>", self.parameters_changed)
        #end of ui

        self.sechd = NONE
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        self.results = []

        # Read XMAX and YMAX from specs
        #self.updateMaxXY()

        self.valve_changed(None)
        #self.cmb_valve.focus_set()
        self.etr_supply.icursor(len(self.str_supply.get()))
        self.etr_supply.focus_set()

    def parameters_changed(self, event):
        self.change_state()

    def valve_changed(self, event):
        error = self.check_valve(self.str_valve.get())
        if error != '':
            self.str_specs.set('Specs: ')
            self.show_error(error)
            return
        self.updateMaxXY()
        self.change_state()
        valve = self.str_valve.get()
        d=self.specs.loc[self.specs['valve']  == valve ]
        self.str_specs.set("Specs: mu: %s, ra: %s ohms, VaMax: %s V, Cga: %s pF, Cg to all but anode: %s pF, Pmax: %s W" % (
            d['mu'].iloc[0],
            d['ra'].iloc[0],
            d['VaMax'].iloc[0],
            d['Cga'].iloc[0],
            d['CgAEA'].iloc[0],
            d['Pmax'].iloc[0]
            ))

    # upodate xmax and ymax from valve specs
    def updateMaxXY(self):
        valve = self.str_valve.get()
        d=self.specs.loc[self.specs['valve']  == valve ]
        DEFAULT_XMAX = d['DefaultXmax'].iloc[0]
        DEFAULT_YMAX = d['DefaultYmax'].iloc[0]
        self.ax.set_ylim(0, d['DefaultYmax'].iloc[0])
        self.ax.set_xlim(0, d['DefaultXmax'].iloc[0])
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        #  self.ax.xaxis.set_ticks(np.arange(0, float(self.etr_Xmax.get()), float(self.etr_Xmax.get())/5), fontsize=20, visible=True)
        self.str_Ymax.set(DEFAULT_YMAX)
        self.str_Xmax.set(DEFAULT_XMAX)

    def clear_chart(self):
        self.ax.clear() # clear previous plot !!!!
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center', labelpad=20)
        self.ax.set_xlabel('Va, V', fontsize=16, loc='center',  labelpad=20)
        self.fig.canvas.draw()
        self.fig.canvas.flush_events()

    # save the plot (.png) and the parameters and results (.csv), with the same name
    def export(self):
        # a value could have been typed without pressing Enter, or the plot could be cleared
        self.change_state()
        if len(self.results) == 0:
            messagebox.showerror('Export', 'Nothing to export. ' + self.str_calculations.get())
            return

        # both files are checked below, so the dialog doesn't ask to overwrite
        name = filedialog.asksaveasfilename(title='Export plot (.png) and results (.csv)', initialfile=self.str_valve.get(),
                                            filetypes=[('PNG and CSV', '*.png')], confirmoverwrite=False)
        if not name: return
        base, ext = os.path.splitext(name)
        if ext.lower() not in ('.png', '.csv'): base = name
        files = [base + '.png', base + '.csv']

        existing = [f for f in files if os.path.exists(f)]
        if existing and not messagebox.askyesno('Export', 'Replace existing files?\n\n' + '\n'.join(existing)): return
        try:
            self.export_csv(files[1])
            self.fig.savefig(files[0], format='png', dpi=150)
        except OSError as e:
            messagebox.showerror('Export', 'Could not save. Is the file open in another program?\n\n%s' % e)
            return
        messagebox.showinfo('Export', 'Saved:\n\n' + '\n'.join(files))

    # spreadsheets expect ; as separator where the decimal point is a comma
    def get_decimal_point(self):
        previous = locale.setlocale(locale.LC_NUMERIC)
        try:
            locale.setlocale(locale.LC_NUMERIC, '')
            return locale.localeconv()['decimal_point']
        except locale.Error:
            return '.'
        finally:
            locale.setlocale(locale.LC_NUMERIC, previous)

    def export_csv(self, filename):
        # parameters, as they were typed
        rows = [('Valve', self.str_valve.get(), '')]
        for name, var, unit in (('Vsupply (B+)', self.str_supply, 'V'), ('Ra', self.str_Ra, 'ohms'), ('Rk', self.str_Rk, 'ohms'),
                                ('Ck', self.str_ck, 'uF'), ('Rl', self.str_rl, 'ohms'), ('Input signal', self.str_inputsignal, 'mVpp'),
                                ('Rg', self.str_rg, 'ohms'), ('Co', self.str_co, 'nF'), ('Cf', self.str_cf, 'pF')):
            rows.append((name, var.get().strip(), unit))
        rows += self.results

        comma = self.get_decimal_point() == ','
        with open(filename, 'w', newline='', encoding='utf-8') as f:
            w = csv.writer(f, delimiter=';' if comma else ',')
            w.writerow(('name', 'value', 'unit'))
            for name, value, unit in rows:
                if comma and self.can_convert_to_float(value): value = value.replace('.', ',')
                w.writerow((name, value, unit))

    def chk_showinterpolation_click(self):
        self.change_state()

    def chk_cathodeloadline_click(self):
        self.change_state()

    def chk_input_signal_swing_click(self):
        if self.chk_input_signal_swing_var.get() == 0:
           self.etr_inputsignal.config({"background": "white"})
        else:
           self.etr_inputsignal.config({"background": "misty rose"})
        self.change_state()

    def quit(self):
        self.window.destroy()

    def read_valvespecs(self):
        df = pd.read_csv('valves_specs.csv', comment='#', sep=',',  engine='python', skipinitialspace=True)
        #if DEBUG: print(df)
        df['valve'] = df['valve'].str.strip()
        self.specs = df

    def read_valvedata(self):
        pd.set_option('display.float_format', '{:20,.20f}'.format)
        pd.set_option('display.max_rows', None)
        pd.set_option('display.max_columns', None)
        #pd.set_option('display.width', None)
        #pd.set_option('display.max_colwidth', None)

        df = pd.read_csv('valves_data.csv', comment='#', sep='\r\n', names=['entire'], engine='python')
        df[['valve', 'curve', 'values']] = df['entire'].str.split(',', n=2, expand=True)
        df = df.drop(['entire'], axis=1)
        df['valve'] = df['valve'].str.strip()
        df['curve'] = df['curve'].str.strip()

        df['values'] = df['values'].apply(np.fromstring, sep=',')
        # a missing value at the end of a line is reported when the valve is selected
        df['values'] = df['values'].apply(lambda v: np.append(v, np.nan) if len(v) % 2 else v)

        df = (df
          .assign(x=df['values'].str[::2], y=df['values'].str[1::2])
          .drop(columns='values')
          .explode(['x', 'y'])
        )
        df["x"] = pd.to_numeric(df["x"])
        df["y"] = pd.to_numeric(df["y"])

        self.df = df.reset_index(drop=True)
        self.curves = {}
        #if DEBUG: print(df)

    # ---- valve model: everything is calculated from the points in valves_data.csv ----

    # returns an error message, or an empty string if valve data in both csv files is usable
    def check_valve(self, valve):
        if len(self.specs.loc[self.specs['valve'] == valve]) == 0:
            return '%s is not in valves_specs.csv' % valve
        try:
            if len(self.get_curves(valve)) < 2: return '%s needs at least 2 grid curves in valves_data.csv' % valve
        except ValueError as e:
            return '%s in valves_data.csv: %s' % (valve, e)
        return ''

    # grid curves of a valve, as Va = f(Ia) functions: {Vg: (function, min Ia, max Ia)}
    def get_curves(self, valve):
        if valve not in self.curves:
            curves = {}
            da = self.df.loc[(self.df['valve'] == valve) & (self.df['curve'] != 'Pmax')]
            top = da['y'].max() * 1.1
            for name, g in da.groupby('curve'):
                x = g['x'].to_numpy(dtype=float)
                y = g['y'].to_numpy(dtype=float)
                # if Ia is the same in consecutive points (e.g. 0 mA), keep the last one
                keep = np.append(np.diff(y) != 0, True)
                x = x[keep]
                y = y[keep]
                if not (np.isfinite(x).all() and np.isfinite(y).all()): raise ValueError('curve %s has an incomplete point' % name)
                if len(x) < 2: raise ValueError('curve %s needs at least 2 points' % name)
                if (np.diff(x) <= 0).any() or (np.diff(y) <= 0).any(): raise ValueError('curve %s must go up in V and mA' % name)
                ia_min = y[0]
                ia_max = y[-1]
                # Curves end at different Ia. Each one is extended above its last point with the
                # triode law (Va is linear with Ia^(2/3)), so that neighbour curves are not
                # disturbed where it ends. The extension is never used as valid data by itself
                k = (x[-1] - x[-2]) / (y[-1]**(2/3) - y[-2]**(2/3))
                u = np.linspace(ia_max**(2/3), top**(2/3), 9)[1:]
                f = PchipInterpolator(np.append(y, u**1.5), np.append(x, x[-1] + k*(u - ia_max**(2/3))), extrapolate=False)
                curves[float(name)] = (f, ia_min, ia_max)
            self.curves[valve] = dict(sorted(curves.items()))
        return self.curves[valve]

    # highest Ia in the curves of a valve
    def get_ia_max(self, valve):
        return max(ia_max for f, ia_min, ia_max in self.get_curves(valve).values())

    # Va for a given Vg and Ia. At constant Ia, Va is almost linear with Vg in a triode,
    # so this is the best direction to interpolate between curves.
    # Returns NaN out of the range of the curves
    def table_va(self, vg, ia):
        vgs = []
        vas = []
        valid = []
        for name, (f, ia_min, ia_max) in self.get_curves(self.str_valve.get()).items():
            if ia < ia_min: continue
            vgs.append(name)
            vas.append(float(f(ia)))
            if ia <= ia_max: valid.append(name)
        if len(valid) < 2 or not (valid[0] - 1e-9 <= vg <= valid[-1] + 1e-9): return math.nan
        return float(PchipInterpolator(vgs, vas)(min(max(vg, valid[0]), valid[-1])))

    # Ia where the valve meets a load line. vg and va are functions of Ia.
    # If there is more than one, returns the closest to near. None if there isn't any
    def solve_ia(self, vg, va, ia_max, near=0):
        diff = lambda ia: self.table_va(vg(ia), ia) - va(ia)
        ias = np.linspace(0, ia_max, 300)
        d = [diff(ia) for ia in ias]
        res = []
        for k in range(len(ias) - 1):
            if math.isfinite(d[k]) and math.isfinite(d[k+1]) and d[k] < 0 <= d[k+1]:
                res.append(brentq(diff, ias[k], ias[k+1]))
        return min(res, key=lambda ia: abs(ia - near)) if res else None

    # mu and ra at the operating point. Datasheet values if curves are not enough
    def calculate_mu_ra(self):
        slope = lambda f, a, b: (f(b) - f(a)) / (b - a)
        mu = ra = math.nan
        va = lambda vg: self.table_va(vg, self.iq)
        for a, b in ((-0.1, 0.1), (-0.1, 0), (0, 0.1)):
            if not math.isfinite(mu): mu = -slope(va, self.vgk + a, self.vgk + b)
        va = lambda ia: self.table_va(self.vgk, ia)
        for a, b in ((0.95, 1.05), (0.95, 1), (1, 1.05)):
            if not math.isfinite(ra): ra = slope(va, self.iq * a, self.iq * b) * 1000
        self.mu_ra_note = ''
        if not (math.isfinite(mu) and math.isfinite(ra) and mu > 0 and ra > 0):
            d = self.specs.loc[self.specs['valve'] == self.str_valve.get()]
            mu = float(d['mu'].iloc[0])
            ra = float(d['ra'].iloc[0])
            self.mu_ra_note = ' (datasheet)'
        self.mu = mu
        self.ra = ra

    # Ck is considered an ideal bypass capacitor
    def has_ck(self):
        return self.etr_ck.get().strip() != '' and float(self.etr_ck.get()) > 0

    def motion_hover(self, event):
        if event.inaxes is not None:
            self.txt_coordinates.config(state=NORMAL)
            x = format(event.xdata, '.2f')
            y = format(event.ydata, '.2f')
            self.txt_coordinates.delete('1.0', END)
            self.txt_coordinates.insert(END, "(%s V, %s mA)" % (x, y))
            self.txt_coordinates.config(state=DISABLED)

            self.lbl_hover.config(text='Vak: %.1f V\nIa:  %.2f mA' % (event.xdata, event.ydata))
            # to the upper right of the mouse, or to the other side if it doesn't fit
            plot = self.canvas.get_tk_widget()
            width = self.lbl_hover.winfo_reqwidth()
            height = self.lbl_hover.winfo_reqheight()
            left = event.guiEvent.x + 14
            top = event.guiEvent.y - height - 10
            if left + width > plot.winfo_width(): left = event.guiEvent.x - width - 14
            if top < 0: top = event.guiEvent.y + 18
            self.lbl_hover.place(x=left, y=top)

            # in matplotlib y = 0 is at the bottom, in tkinter it is at the top
            x = event.x
            y = self.fig.bbox.height - event.y
            x_axis = self.fig.bbox.height - self.ax.bbox.y0
            y_axis = self.ax.bbox.x0
            for line, coords in zip(self.hover_lines, ((x, y, x, x_axis), (x, y, y_axis, y))):
                plot.coords(line, *coords)
                plot.itemconfigure(line, state='normal')
                plot.tag_raise(line)
        else:
            self.hide_hover()

    def hide_hover(self, event=None):
        self.lbl_hover.place_forget()
        for line in self.hover_lines: self.canvas.get_tk_widget().itemconfigure(line, state='hidden')

    # returns an error message, or an empty string if every parameter is valid
    def check_parameters(self):
        # name, entry, mandatory, zero allowed
        checks = [
            ('Vsupply', self.etr_supply, True, False),
            ('Ra', self.etr_Ra, True, False),
            ('Rk', self.etr_Rk, True, True),
            ('Xmax', self.etr_Xmax, True, False),
            ('Ymax', self.etr_Ymax, True, False),
            ('Rl', self.etr_rl, True, False),
            ('Ck', self.etr_ck, False, True),
            ('input signal', self.etr_inputsignal, False, False),
            ('Cf', self.etr_cf, False, True),
            ('Rg', self.etr_rg, False, True),
            ('Co', self.etr_co, False, False),
        ]
        for name, entry, mandatory, zero_allowed in checks:
            value = entry.get().strip()
            if value == '':
                if mandatory: return '%s is mandatory' % name
                continue
            if self.can_convert_to_float(value) == False or not math.isfinite(float(value)):
                return '%s must be a number' % name
            if float(value) < 0 or (float(value) == 0 and not zero_allowed):
                return '%s must be %s 0' % (name, 'at least' if zero_allowed else 'greater than')
        return ''

    # show an error and remove results that no longer match the parameters
    def show_error(self, message):
        self.clear_chart()
        self.str_Vq.set('')
        self.str_Vag.set('')
        self.str_Iq.set('')
        self.str_Vgk.set('')
        self.str_cutoff.set('')
        self.lbl_calculations.config(fg='red')
        self.str_calculations.set('Error: ' + message)

    # function to plot loadline or refresh plot
    def change_state(self):
        # forget results from previous plot
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        self.sechd = NONE
        self.results = []

        # check values are valid
        error = self.check_valve(self.str_valve.get())
        if error == '': error = self.check_parameters()
        if error != '':
            self.show_error(error)
            return
        self.lbl_calculations.config(fg='green')

        self.clear_chart()

        ymax = float(self.str_Ymax.get())
        xmax = float(self.str_Xmax.get())
        self.fig.canvas.draw()
        self.fig.canvas.flush_events()

        # select valve
        valve = self.str_valve.get()

        # setup plot
        self.ax.set_title(valve, fontsize=24, pad=30, weight='bold')
        self.ax.yaxis.set_major_locator(MaxNLocator(nbins=6, steps=[1, 2, 5, 10]))
        self.ax.xaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.yaxis.set_minor_locator(AutoMinorLocator(5))
        self.ax.grid(which="both", axis='both', color='slategray', linestyle='--', linewidth=0.7)
        #self.ax.set_ylabel('Ia, mA', fontsize=16, loc='center')
        #self.ax.set_xlabel('Va, V', fontsize=16, loc='center')

        # operating point: the DC load line includes Ra and Rk, because X axis is anode to cathode voltage
        Vs = float(self.str_supply.get())
        Ra = float(self.str_Ra.get())
        Rk = float(self.str_Rk.get())
        Rl = float(self.str_rl.get())
        ia_max = self.get_ia_max(valve)
        iq = self.solve_ia(lambda ia: -ia*Rk/1000, lambda ia: Vs - ia*(Ra+Rk)/1000, min(ia_max, Vs*1000/(Ra+Rk)))
        if iq is None or iq <= 0:
            self.show_error('no operating point within the range of the valve curves')
            return
        self.iq = iq
        self.vq = Vs - iq*(Ra+Rk)/1000
        self.vgk = 0.0 - iq*Rk/1000
        self.str_Vq.set(format(self.vq, ".2f"))
        self.str_Vag.set(format(self.vq - self.vgk, ".2f"))
        self.str_Iq.set(format(self.iq, ".2f"))
        self.str_Vgk.set(format(self.vgk, ".2f"))
        self.calculate_mu_ra()

        # plot cathode line
        if self.chk_cathodeloadline_var.get() == 1:
            ias = np.linspace(0, ia_max, 300)
            self.ax.plot([self.table_va(-ia*Rk/1000, ia) for ia in ias], ias, '-', color='green', linewidth=1)

        # get input signal swing values
        if self.chk_input_signal_swing_var.get() == 1:
            self.input_swing()

        # plot grid lines using existent points and interpolation
        self.ax.set_ylim(0, ymax)
        self.ax.set_xlim(0, xmax)
        for name, (f, curve_min, curve_max) in self.get_curves(valve).items():
            ynew = np.linspace(curve_min, curve_max, 1000)
            xnew = f(ynew)
            self.ax.plot(xnew, ynew, '-', color='black', linewidth=1)

            # annotate grid curves where they leave the visible area
            visible = np.flatnonzero((xnew <= xmax) & (ynew <= ymax))
            if len(visible) == 0: continue
            label = 'Vg = 0V' if name == 0 else '%gV' % name
            self.ax.annotate(label, xy=(xnew[visible[-1]], ynew[visible[-1]]), rotation=0, fontweight='bold')

        # plot Pmax using points
        df = self.df
        da=df.loc[(df['curve'] == 'Pmax') & (df['valve']  == valve), ['valve','curve','x','y'] ].dropna()
        x_positive = da['x']
        y_positive = da['y']
        pmax=self.specs.loc[self.specs['valve']  == valve ]['Pmax'].iloc[0]
        # Pmax points are optional
        if len(da) >= 3:
            # try interpolation
            xnew = np.linspace(x_positive.min(), x_positive.max(), 300)
            spl = make_interp_spline(x_positive, y_positive, k=2)  # type: BSpline
            ynew = spl(xnew)
            # add Pmax legend
            self.ax.plot(xnew, ynew, 'r--', linewidth=1, label='Pmax = %sW' % str(pmax) )

        # plot DC loadline
        self.ax.plot([Vs, 0], [0, Vs*1000/(Ra+Rk)], '-', color='blue', linewidth=2, label='DC load line')

        # plot AC loadline: goes through the operating point, with Ra in parallel with Rl
        rac = self.ac_load()
        self.ax.plot([self.vq + self.iq*rac/1000, 0], [0, self.iq + self.vq*1000/rac], '--', color='deepskyblue', linewidth=1.2, label='AC load line')

        # plot input signal swing
        if self.swingl != NONE and self.swingr != NONE and self.chk_input_signal_swing_var.get() == 1:
            self.ax.plot([self.swingl[2], self.swingr[2]], [self.swingl[1], self.swingr[1]], '-', color='orange', linewidth=2.7)

        # plot quiscient at the end
        self.ax.plot(self.vq, self.iq, 'ro', markersize=6)

        self.ax.legend(loc='upper left')
        self.canvas.draw()

        # results to export
        self.results = [
            ('Vak (Vq)', '%.2f' % self.vq, 'V'),
            ('Va to ground', '%.2f' % (self.vq - self.vgk), 'V'),
            ('Iq', '%.2f' % self.iq, 'mA'),
            ('Vgk', '%.2f' % self.vgk, 'V'),
            ('mu at Q' + self.mu_ra_note, '%.1f' % self.mu, ''),
            ('ra at Q' + self.mu_ra_note, '%d' % self.ra, 'ohms'),
        ]

        # calculate_gain_impedance
        self.calculate_gain_impedance()

        # calculate and show 2HD
        self.calculate_2hd()
        if self.sechd != NONE:
            sechd = '<0.1' if self.sechd < 0.1 else '~%.1f' % self.sechd
            self.str_calculations.set(self.str_calculations.get() + ', 2HD: %s %% (table estimate)' % sechd)
            for name, end in (('Swing, positive peak', self.swingl), ('Swing, negative peak', self.swingr)):
                self.results.append((name + ', Vgk', '%.2f' % end[0], 'V'))
                self.results.append((name + ', Ia', '%.2f' % end[1], 'mA'))
                self.results.append((name + ', Vak', '%.2f' % end[2], 'V'))
            self.results.append(('2HD (table estimate)', '%.1f' % self.sechd, '%'))
        elif self.swing_msg != '':
            self.str_calculations.set(self.str_calculations.get() + ', ' + self.swing_msg)
            self.results.append(('Swing', self.swing_msg.replace('Swing: ', ''), ''))

    # AC load seen between anode and cathode, ohms. Rk is included if it is not bypassed
    def ac_load(self):
        Ra = float(self.str_Ra.get())
        Rl = float(self.str_rl.get())
        Rk = 0 if self.has_ck() else float(self.str_Rk.get())
        return Ra*Rl/(Ra+Rl) + Rk

    # ends of the swing: [Vgk, Ia, Va]
    def input_swing(self):
        self.swingl = NONE
        self.swingr = NONE
        self.swing_msg = ''
        inputVpp = self.str_inputsignal.get()
        if len(inputVpp.strip()) == 0: return
        rac = self.ac_load()
        # without Ck, cathode voltage follows the signal and reduces Vgk
        Rk = 0 if self.has_ck() else float(self.str_Rk.get())
        ia_max = min(self.get_ia_max(self.str_valve.get()), self.iq + self.vq*1000/rac)
        ends = []
        for vin in (float(inputVpp)/2000, -float(inputVpp)/2000):
            vg = lambda ia: self.vgk + vin - (ia - self.iq)*Rk/1000
            va = lambda ia: self.vq - (ia - self.iq)*rac/1000
            # positive grid: Vgk would still be above 0 at the Ia where the valve meets the load line
            if vin > 0 and self.vgk + vin > 0:
                ia0 = self.iq + (self.vgk + vin)*1000/Rk if Rk > 0 else math.inf
                if ia0 > ia_max or not self.table_va(0, ia0) <= va(ia0):
                    self.swing_msg = 'Swing: grid goes positive'
                    return
            ia = self.solve_ia(vg, va, ia_max, self.iq)
            if ia is None:
                if self.table_va(vg(0), 0) >= va(0):
                    self.swing_msg = 'Swing: valve cuts off'
                else:
                    self.swing_msg = 'Swing: out of range of the valve curves'
                return
            ends.append([vg(ia), ia, va(ia)])

        if self.chk_showinterpolation_var.get() == 1:
            for end in ends:
                ias = np.linspace(0, ia_max, 300)
                self.ax.plot([self.table_va(end[0], ia) for ia in ias], ias, '-', color='green', linewidth=1)
        self.swingl, self.swingr = ends

    def can_convert_to_float(self, string):
        try:
            result = float(string)
            return True
        except ValueError:
            return False

    def calculate_2hd(self):
        self.sechd = NONE
        if len(self.str_Vq.get()) == 0: return
        if self.swingl != NONE and self.swingr != NONE:
            A = self.swingl[2]
            B = self.vq
            C = self.swingr[2]
            AB = B - A
            BC = C - B
            if DEBUG:
                print('\n\n\nAB: %f' % AB)
                print('BC: %f' % BC)
                print('A: %f' % A)
                print('B: %f' % B)
                print('C: %f' % C)
            self.sechd = abs((AB - BC) / (2 * (AB+BC)) * 100)
            #print('2: %f' % self.sechd)
            #self.sechd = (( B - ((C+A)/2) ) / (C - A) ) * 100
            #print('2: %f' % self.sechd)

    # calculate gain, power diss, output impedance, etc.
    def calculate_gain_impedance(self):
        valve = self.str_valve.get()
        mu = self.mu
        ra = self.ra
        if len(self.etr_Ra.get()) == 0: return
        Ra = float(self.etr_Ra.get())
        if len(self.etr_rl.get()) == 0: return
        if len(self.etr_rl.get()) != 0 and self.can_convert_to_float(self.etr_rl.get()) == False: return
        Rl = float(self.etr_rl.get())

        #sin cap
        if not self.has_ck():
            if len(self.etr_Rk.get()) == 0: return
            if len(self.etr_Rk.get()) != 0 and self.can_convert_to_float(self.etr_Rk.get()) == False: return
            Rk = float(self.etr_Rk.get())
            g=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra+(Rk*(mu+1)))
            gdb=(math.log10(g))*20
            aoi =(Ra*(ra+(Rk*(mu+1))))/(Ra+ra+(Rk*(mu+1)))
            # anode load is Ra in parallel with Rl
            coi = 0 if Rk == 0 else 1/((1/((1/((1/Ra)+(1/Rl))+ra)/(mu+1)))+(1/Rk))
            self.str_calculations.set('A: %.1f %.1f dB, P: %.2f W, anode output impedance: %d ohms, cathode output impedance: %d ohms' % (g, gdb, self.vq * self.iq / 1000, aoi, coi))
            Cga = self.specs.loc[self.specs['valve']  == valve ]['Cga'].iloc[0]
            CgAEA = self.specs.loc[self.specs['valve']  == valve ]['CgAEA'].iloc[0]
            Cf = 0
            if len(self.str_cf.get()) != 0 and self.can_convert_to_float(self.str_cf.get()) == TRUE:
                Cf = float(self.str_cf.get())
            miller_capacitance = (Cf+Cga)*(g+1)
            total_input_capacitance = CgAEA + miller_capacitance
            self.results += [
                ('A', '%.1f' % g, ''),
                ('A', '%.1f' % gdb, 'dB'),
                ('P', '%.2f' % (self.vq * self.iq / 1000), 'W'),
                ('Anode output impedance', '%d' % aoi, 'ohms'),
                ('Cathode output impedance', '%d' % coi, 'ohms'),
                ('Total input capacitance', '%.1f' % total_input_capacitance, 'pF'),
                ('Miller capacitance', '%.1f' % miller_capacitance, 'pF'),
            ]
            self.str_calculations.set(self.str_calculations.get() + ', Total_Input_Capacitance: %d pf (Miller: %d pf)' % (total_input_capacitance, miller_capacitance))
            self.calculate_cutoff(aoi, total_input_capacitance, mu, ra)
        else:
            gcc=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra)
            gdb=(math.log10(gcc))*20
            aoi = (Ra*ra)/(Ra+ra)
            self.str_calculations.set('A: %.1f %.1f dB, P: %.2f W, anode output impedance: %d ohms' % (gcc, gdb, self.vq * self.iq / 1000, aoi))
            Cga = self.specs.loc[self.specs['valve']  == valve ]['Cga'].iloc[0]
            CgAEA = self.specs.loc[self.specs['valve']  == valve ]['CgAEA'].iloc[0]
            Cf = 0
            if len(self.str_cf.get()) != 0 and self.can_convert_to_float(self.str_cf.get()) == TRUE:
                Cf = float(self.str_cf.get())
            miller_capacitance = (Cf+Cga)*(gcc+1)
            total_input_capacitance = CgAEA + miller_capacitance
            self.results += [
                ('A', '%.1f' % gcc, ''),
                ('A', '%.1f' % gdb, 'dB'),
                ('P', '%.2f' % (self.vq * self.iq / 1000), 'W'),
                ('Anode output impedance', '%d' % aoi, 'ohms'),
                ('Total input capacitance', '%.1f' % total_input_capacitance, 'pF'),
                ('Miller capacitance', '%.1f' % miller_capacitance, 'pF'),
            ]
            self.str_calculations.set(self.str_calculations.get() + ', Total_Input_Capacitance: %d pf (Miller: %d pf)' % (total_input_capacitance, miller_capacitance))
            self.calculate_cutoff(aoi, total_input_capacitance, mu, ra)


        """
        #sin cap
        g=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra+(Rk*(mu+1)))
        gdb=(LOG10(g))*20
        anode output impedance =(Ra*(ra+(Rk*(mu+1))))/(Ra+ra+(Rk*(mu+1)))
        cathode output impedance = 1/((1/((1/((1/Ra)+(1/Rl))+ra)/(mu+1)))+(1/Rk))
        total input capacitance = Cgaea +((Cf+Cga)*(g+1))
        #####################################
        #con cap
        gcc=(mu*(1/((1/Ra)+(1/Rl))))/((1/((1/Ra)+(1/Rl)))+ra)
        gdb=(LOG10(gcc))*20
        anode output impedance = (Ra*ra)/(Ra+ra)
        total input capacitance = Cgaea +((Cf+Cga)*(gcc+1))
        #####################################
        cutoff frequencies: see calculate_cutoff
        """

    # cutoff frequencies. Each one is calculated on its own, as if the others did not exist
    def calculate_cutoff(self, zo, cin, mu, ra):
        Ra = float(self.etr_Ra.get())
        Rl = float(self.etr_rl.get())
        Rk = float(self.etr_Rk.get())
        res = []

        # low frequencies: Co with anode output impedance + Rl (-3dB)
        if self.etr_co.get().strip() != '':
            Co = float(self.etr_co.get()) / 1e9
            f = 1/(2*math.pi*(zo+Rl)*Co)
            res.append('low (Co): %s -3 dB' % self.format_freq(f))
            self.results.append(('Low cutoff (Co), -3 dB', '%.1f' % f, 'Hz'))

        # high frequencies: Rg with total input capacitance (-3dB). Source impedance is not included
        if self.etr_rg.get().strip() != '' and float(self.etr_rg.get()) > 0:
            Rg = float(self.etr_rg.get())
            f = 1/(2*math.pi*Rg*cin/1e12)
            res.append('high (Rg): %s -3 dB' % self.format_freq(f))
            self.results.append(('High cutoff (Rg), -3 dB', '%.0f' % f, 'Hz'))

        # Ck: frequency where gain, in dB, is halfway between the bypassed and unbypassed values
        if self.has_ck() and Rk > 0:
            Ck = float(self.etr_ck.get()) / 1e6
            step = 1 + Rk*(mu+1)/(1/((1/Ra)+(1/Rl)) + ra)
            f = math.sqrt(step)/(2*math.pi*Rk*Ck)
            drop = 10*math.log10(step)
            res.append('Ck half boost: %s -%.1f dB' % (self.format_freq(f), drop))
            self.results.append(('Ck half boost, -%.1f dB' % drop, '%.1f' % f, 'Hz'))

        text = 'Q: mu: %.1f, ra: %d ohms%s' % (mu, ra, self.mu_ra_note)
        if res: text += ' | Cutoff: ' + ', '.join(res)
        self.str_cutoff.set(text)

    def format_freq(self, f):
        if f >= 1000: return '%.1f kHz' % (f/1000)
        if f >= 100: return '%.0f Hz' % f
        return '%.1f Hz' % f

window = Tk()
window.title('andmarti Load Line Plotter')
#window.state('zoomed')
start = mclass(window)
window.mainloop()

# CHANGELOG
# ---------
# 2026-12-17 - bug fixes (calculation formulas were not changed)
#  - Rl is mandatory.
#  - Parameters are validated. If one is invalid, the plot and the previous
#    results are cleared and the reason is shown in red.
#  - Input swing: points without data (NaN) are no longer taken as crossings
#    with the load line. A message is shown if the swing is out of the range
#    of the valve curves, or if the grid goes positive.
#  - 2HD is only shown if both ends of the current swing exist. It used to
#    keep the previous swing when the swing was disabled.
#  - Ck = 0.0 is now the same as 0 or empty (no bypass capacitor).
#  - Xmax and Ymax accept decimals, and Y axis ticks adapt to Ymax.
#  - Rk = 0 is accepted: the operating point is on the 0V grid curve.
#  - A message is shown if there is no operating point, instead of crashing.
#  - Grid curves use monotone interpolation (PCHIP), so they never go below
#    0 mA, and they are drawn up to the edge of the plot or their last point.
#
# 2026-12-17 - new features
#  - Cutoff frequencies: Co with Rl, Rg with input capacitance, and Ck.
#  - The Miller part of the total input capacitance is shown.
#  - Rg and Co are validated. Leave them empty to skip their cutoff frequency.
#
# 2026-12-17 - calculations
#  - One valve model, interpolated from valves_data.csv, is used for everything.
#    It replaces the parabolic fit (operating point) and griddata (swing), whose
#    differences showed up as false 2HD.
#  - DC load line: Ra + Rk (it was only Ra).
#  - mu and ra are calculated at the operating point. valves_specs.csv values
#    are only used if the curves are not enough.
#  - AC load line with Ra in parallel with Rl. The swing is calculated on it, and
#    includes cathode feedback if there is no Ck.
#  - 2HD is an estimate: it is very sensitive to reading errors in the curves.
#  - Miller capacitance uses A + 1.
#  - Anode to ground voltage, mu and ra are shown.
#
# 2026-12-17 - others
#  - QUIT closes the window instead of creating a second one.
#  - README: added pandas, numpy and pillow to the requirements.
#  - Cursor position moved next to the checkboxes: it was hidden by the Windows taskbar.
#  - Vq is labeled as Vak, and anode to ground voltage has its own row.
#
# 2026-12-17 - full review
#  - Grid curves are extended above their last point (Va linear with Ia^(2/3)) to
#    interpolate their neighbours. Va used to jump up to 1.7 V where a curve ended,
#    which affected mu, ra and 2HD near that point.
#  - Cathode output impedance: the anode load is Ra in parallel with Rl (it was only Ra).
#  - valves_data.csv: spaces around names do not matter, curves can start above 0 mA or
#    with several 0 mA points, and Pmax is optional.
#  - A message is shown if the data of a valve is missing or wrong, instead of crashing.
#  - README: full usage guide.
#
# 2026-12-17 - export
#  - EXPORT saves the plot (.png) and the parameters and results (.csv).
#
# 2026-12-20
#  - Wider valve list, for longer names.
#  - Plate voltage and current are shown next to the mouse when it is over the plot,
#    with dashed lines to both axes.
#  - The valve list shows up to 20 valves before the scrollbar.
