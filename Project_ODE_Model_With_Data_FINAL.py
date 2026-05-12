import marimo

__generated_with = "0.23.5"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return (mo,)


@app.cell
def _():
    import numpy as np
    import pandas as pd
    from scipy.integrate import solve_ivp
    import matplotlib.pyplot as plt

    # recall numpy is for math, arrays, time vectors
    # solve_ivp is for differential equations / ODEs
    # matplotlib will be used for our graphs, DO curves, algae plots
    return np, pd, plt, solve_ivp


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    # Baltimore Harbor 3-CSTR Dissolved Oxygen and Algae Model

    ## ENCH 470 Project
    ## Group D


    This project models dissolved oxygen, algae biomass, and nitrate in Baltimore Harbor using a simplified 3-CSTR model.

    Baltimore Harbor can experience water-quality problems when algae grow too much. When algae die and decompose, oxygen can be consumed in the water. This can lower dissolved oxygen, especially near the bottom layer.

    To simplify the harbor, we separated the water column into three layers:

    - Top layer: 0–5 m
    - Middle layer: 5–10 m
    - Bottom layer: 10–15 m

    Each layer tracks three variables:

    - Dissolved oxygen concentration, DO
    - Algae/chlorophyll biomass, X
    - Nitrate concentration, C

    This gives a total of 9 ordinary differential equations.

    The goal of this notebook is to use real water-quality data and a simplified CSTR model to understand how oxygen, algae, and nitrate may change over time in different water layers.
    """)
    return


@app.function
def harbor_model(t, y, DO_cons, DO_reaer, DO_s, M_io, V, M_TM, M_MB, X_grow, X_cons, C_cons, DO_Ti, DO_Mi, DO_Bi, X_Ti, X_Mi, X_Bi, C_Ti, C_Mi, C_Bi):

    """
    State Variables:

    DO_T = dissolved oxygen in top layer
    DO_M = dissolved oxygen in middle layer
    DO_B = dissolved oxygen in bottom layer

    X_T = chlorophyll in top layer
    X_M = chlorophyll in middle layer
    X_B = chlorophyll in bottom layer

    C_T = Nitrate in top layer
    C_M = Nitrate in middle layer
    C_B = Nitrate in bottom layer
    """

    # Unpack State Variables

    DO_T, DO_M, DO_B, X_T, X_M, X_B, C_T, C_M, C_B = y 

    # Top Layer Dissolved Oxygen Balance 

    dDO_Tdt = -DO_cons*X_T + DO_reaer*(DO_s - DO_T) + (M_io/V)*(DO_Ti - DO_T) + (M_TM/V)*(DO_M - DO_T) 

    # Middle Layer DO Balance

    dDO_Mdt = -DO_cons*X_M - (M_io/V)*(DO_Mi - DO_M) + (M_TM/V)*(DO_T - DO_M) + (M_MB/V)*(DO_B - DO_M)

    # Bottom Layer DO Balance

    dDO_Bdt = -DO_cons*X_B - (M_io/V)*(DO_Bi - DO_B) + (M_MB/V)*(DO_M - DO_B)

    # Top Layer ALGAE Balance

    dX_Tdt = (M_io/V)*(X_Ti - X_T) + X_grow*C_T - X_cons*X_T + (M_TM/V)*(X_M - X_T)

    # Middle Layer ALGAE Balance

    dX_Mdt = (M_io/V)*(X_Mi - X_M) + X_grow*C_M - X_cons*X_M + (M_TM/V)*(X_T - X_M) + (M_MB/V)*(X_B - X_M)

    # Bottom Layer ALGAE Balance

    dX_Bdt = (M_io/V)*(X_Bi - X_B) + X_grow*C_B - X_cons*X_B + (M_MB/V)*(X_M - X_B)

    # Top Layer Nitrate Balance

    dC_Tdt = (M_io/V)*(C_Ti - C_T) - C_cons*X_T + (M_TM/V)*(C_M - C_T) 

    # Middle Layer Nitrate Balance

    dC_Mdt = (M_io/V)*(C_Mi - C_M) - C_cons*X_M + (M_TM/V)*(C_T - C_M) + (M_MB/V)*(C_B - C_M) 

    # Bottom Layer Nitrate Balance

    dC_Bdt = (M_io/V)*(C_Bi - C_B) - C_cons*X_B + (M_MB/V)*(C_M - C_B) 

    # Return ODE System

    return [
        dDO_Tdt,
        dDO_Mdt,
        dDO_Bdt,
        dX_Tdt,
        dX_Mdt,
        dX_Bdt,
        dC_Tdt,
        dC_Mdt,
        dC_Bdt
    ]


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Hydraulic Values for the CSTR Model

    This section calculates the volume of each CSTR layer and the flow rate.

    Found from Google Maps, the WT5.1 area is modeled as a square section of water:

    $$
    2700 \ \text{m} \times 2700 \ \text{m}
    $$

    The total depth is assumed to be 15 m. Since the model has three layers, each layer is 5 m deep:

    - Top layer: 0–5 m
    - Middle layer: 5–10 m
    - Bottom layer: 10–15 m

    The volume of each layer is calculated using:

    $$
    V_{\text{layer}} = L \times W \times h
    $$

    where \(L\) is length, \(W\) is width, and \(h\) is the layer thickness.

    The total volume is:

    $$
    V_{\text{total}} = V_{\text{top}} + V_{\text{middle}} + V_{\text{bottom}}
    $$

    To estimate the main exchange flow rate, the residence-time equation is used:

    $$
    Q_{io} = \frac{V_{\text{total}}}{\tau}
    $$

    where tau is residence time. For this model, we used a residence time of 30 days.
    """)
    return


@app.cell
def _():
    # Dimensions of the WT5.1 model area
    L = 2700   # m
    W = 2700   # m

    # Each layer is 5 m deep
    h_top = 5
    h_middle = 5
    h_bottom = 5

    # Area of the model section
    A = L * W

    # Volumes of each layer
    V_top = A * h_top
    V_middle = A * h_middle
    V_bottom = A * h_bottom

    # Total model volume
    V_total = V_top + V_middle + V_bottom

    # Residence time
    tau = 30   # days

    # Main volumetric flow rate
    Q_io = V_total / tau

    # Convert to liters
    V_top_L = V_top * 1000
    V_middle_L = V_middle * 1000
    V_bottom_L = V_bottom * 1000
    V_total_L = V_total * 1000
    Q_io_L_day = Q_io * 1000

    print("Top layer volume:", V_top, "m^3")
    print("Middle layer volume:", V_middle, "m^3")
    print("Bottom layer volume:", V_bottom, "m^3")
    print("Total volume:", V_total, "m^3")
    print("Total volume:", V_total_L, "L")
    print("Main flow rate:", Q_io, "m^3/day")
    print("Main flow rate:", Q_io_L_day, "L/day")
    return Q_io, V_top


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Hydraulic Results

    The top, middle, and bottom layers have the same volume because each layer is 5 m deep.

    Each layer volume is:

    $$
    V_{\text{layer}} = 3.645 \times 10^{7} \ \text{m}^{3}
    $$

    The total model volume is:

    $$
    V_{\text{total}} = 1.0935 \times 10^{8} \ \text{m}^{3}
    $$

    Using a 30-day residence time, the main exchange flow rate is:

    $$
    Q_{io} = 3.645 \times 10^{6} \ \text{m}^{3}/\text{day}
    $$

    This flow rate is a volumetric flow rate. It represents how much water is exchanged through the simplified model per day.

    ---
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ## Data Loading

    The following section loads the monthly Baltimore Harbor water-quality data.

    The data includes measurements for water-quality parameters:

    - Chlorophyll, CHLA
    - Dissolved oxygen, DO
    - Nitrate
    - Water temperature


    The data is filtered from 2021 to 2022. The measurements are then separated into top, middle, and bottom layers based on depth.

    The water-quality data come from Maryland DNR Eyes on the Bay. The WT5.1 station is listed as a Baltimore Harbor station.
    """)
    return


@app.cell
def _(np, pd, plt):
    # Load data
    fn = 'monthlyData.csv'
    data = pd.read_csv(fn)

    # Convert SampleDate to datetime
    data['SampleDate'] = pd.to_datetime(data['SampleDate'])

    rows = len(data)

    iyr = 2021
    fyr = 2022


    # Function equivalent to MATLAB getData
    def getData(iyr, fyr, param, t):

        # Filter by parameter and year range
        mask = (
            (t['Parameter'] == param) &
            (t['SampleDate'].dt.year >= iyr) &
            (t['SampleDate'].dt.year <= fyr)
        )

        filtered = t.loc[mask].copy()

        dates = filtered['SampleDate'].to_numpy()
        vals = filtered['MeasureValue'].to_numpy()
        depths = filtered['Depth'].to_numpy()

        # Unique sorted dates
        dates_sorted = np.sort(np.unique(dates))

        # rows:
        # 0 = surface
        # 1 = middle
        # 2 = bottom
        vals_sorted = np.zeros((3, len(dates_sorted)))

        for i, current_date in enumerate(dates_sorted):

            idx = (dates == current_date)

            D1 = depths[idx]
            v1 = vals[idx]

            # Surface (<= 5 m)
            idxs = D1 <= 5
            vals_sorted[0, i] = np.nanmean(v1[idxs])

            # Middle (<= 10 m)
            idxm = D1 <= 10
            vals_sorted[1, i] = np.nanmean(v1[idxm])

            # Bottom (> 10 m)
            idxb = D1 > 10
            vals_sorted[2, i] = np.nanmean(v1[idxb])

        return dates_sorted, vals_sorted

    # Extract datasets
    d0, v0 = getData(iyr, fyr, 'CHLA', data)
    d1, v1 = getData(iyr, fyr, 'DO', data)
    d2, v2 = getData(iyr, fyr, 'NO3F', data)
    d3, v3 = getData(iyr, fyr, 'SALINITY', data)
    d4, v4 = getData(iyr, fyr, 'WTEMP', data)

    # Calculate DO saturation
    DOsat = np.zeros((3, len(d1)))

    # Convert datetime to numeric for interpolation
    d1_num = pd.to_datetime(d1).astype(np.int64)
    d3_num = pd.to_datetime(d3).astype(np.int64)
    d4_num = pd.to_datetime(d4).astype(np.int64)

    for i in range(3):

        for j in range(len(d1)):

            saln = np.interp(d1_num[j], d3_num, v3[i, :])

            temp = np.interp(d1_num[j], d4_num, v4[i, :])

            DOsat[i, j] = (
                14.5532
                - 0.38217 * temp
                + 0.0054258 * temp**2
                - (saln / 1.80655)
                * (
                    0.1665
                    - 0.005866 * temp
                    + 9.796e-5 * temp**2
                )
            )


    # Plot DO saturation
    plt.figure(figsize=(10, 5))

    plt.scatter(d1, DOsat[0, :], label='surface')
    plt.scatter(d1, DOsat[1, :], label='middle')
    plt.scatter(d1, DOsat[2, :], label='bottom')

    plt.legend()
    plt.title('DOsat')

    plt.show()

    # Plot Chlorophyll
    plt.figure(figsize=(10, 5))

    plt.scatter(d0, v0[0, :], label='surface')
    plt.scatter(d0, v0[1, :], label='middle')
    plt.scatter(d0, v0[2, :], label='bottom')

    plt.legend()
    plt.title('Chlorophyll')

    plt.show()

    # Plot Nitrate
    plt.figure(figsize=(10, 5))

    plt.scatter(d2, v2[0, :], label='surface')
    plt.scatter(d2, v2[1, :], label='middle')
    plt.scatter(d2, v2[2, :], label='bottom')

    plt.legend()
    plt.title('Nitrate')

    plt.show()
    return DOsat, v0, v1, v2


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ### Data Processing Results

    After this section, the measured water-quality data are organized by date and depth layer.

    The main processed arrays are:

    - `v0`: chlorophyll values by layer
    - `v1`: dissolved oxygen values by layer
    - `v2`: nitrate values by layer
    - `v3`: salinity values by layer
    - `v4`: water temperature values by layer
    - `DOsat`: estimated dissolved oxygen saturation value by layer

    These values are used later to set the initial conditions for the ODE model.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Model Parameters and Initial Conditions

    Now we can set the parameters for our ODE model.

    The model uses measured data as the initial conditions for:

    - Dissolved oxygen
    - Chlorophyll/algae biomass
    - Nitrate

    The hydraulic values come from the CSTR volume and residence-time calculations:

    - `V` is the volume of one CSTR layer
    - `M_io` is the main exchange flow rate

    The vertical mixing values were assumed and kept simple for now. They are included as smaller exchange terms between the top, middle, and bottom layers.

    There are also multiple parameters which can be adjusted for fit, including:
    - DO consumption rate
    - DO reaeration rate
    - Algae growth rate
    - Algae decay/consumption rate
    - Nitrate consumption rate
    """)
    return


@app.cell
def _(DOsat, Q_io, V_top, np, solve_ivp, v0, v1, v2):
    # set unchanging parameters
    DO_cons = 0.001
    DO_reaer = 0.005
    V = V_top # L
    M_io = Q_io # L/day
    M_TM = Q_io/1000 # L/day
    M_MB = Q_io/10000 # L/day
    X_grow = 0.07
    X_cons = 0.06
    C_cons = 0.001 

    iter = 1
    # Set initial values and parameters
    y = [v1[0,iter], v1[1,iter], v1[2,iter], v0[0,iter], v0[1,iter], v0[2,iter], v2[0,iter], v2[1,iter], v2[2,iter]]
    DO_Ti, DO_Mi, DO_Bi, X_Ti, X_Mi, X_Bi, C_Ti, C_Mi, C_Bi = [v1[0,iter], v1[1,iter], v1[2,iter], v0[0,iter], v0[1,iter], v0[2,iter], v2[0,iter], v2[1,iter], v2[2,iter]] #CHANGED THIS
    DO_s = DOsat[0,iter]
    t_span = (0, 30)
    t_eval = np.linspace(0, 30, 100)

    # Solve system of ODEs
    sol = solve_ivp(harbor_model, t_span, y, 
        args = (DO_cons, DO_reaer, DO_s, M_io, V, M_TM, M_MB, X_grow, X_cons, C_cons, DO_Ti, DO_Mi, DO_Bi, X_Ti, X_Mi, X_Bi, C_Ti, C_Mi, C_Bi), t_eval=t_eval) #CHANGED THIS
    return (sol,)


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Model Result: Dissolved Oxygen

    This following plot shows the simulated dissolved oxygen concentration in the top, middle, and bottom layers over 30 days.

    Dissolved oxygen is important because low oxygen can affect aquatic life. In algae bloom problems, oxygen can decrease when algae die and decompose.
    """)
    return


@app.cell
def _(plt, sol):
    # Plot DO concentration over time
    plt.plot(sol.t, sol.y[0],label='Top')
    plt.plot(sol.t, sol.y[1],label='Middle')
    plt.plot(sol.t, sol.y[2],label='Bottom')
    plt.title('Dissolved Oxygen')
    plt.xlabel('Time (days)')
    plt.ylabel('Concentration (mg/L)')
    plt.legend() 
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Model Result: Chlorophyll

    The plot below shows the algae as chlorophyll in the top, middle, and bottom layers.

    Algae is included because algae growth is related to nutrient availability and dissolved oxygen changes.
    """)
    return


@app.cell
def _(plt, sol):
    # plot Algae concentration over time
    plt.plot(sol.t, sol.y[3],label='Top')
    plt.plot(sol.t, sol.y[4],label='Middle')
    plt.plot(sol.t, sol.y[5],label='Bottom')
    plt.title('Chlorophyll (Algae)')
    plt.xlabel('Time (days)')
    plt.ylabel('Concentration (ug/L)')
    plt.legend() 
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Model Result: Nitrate

    The following plot shows the nitrate concentration in the top, middle, and bottom layers.

    Nitrate is included because it is a nutrient that can support algae growth.
    """)
    return


@app.cell
def _(plt, sol):
    # Plot Nitrate concentration over time
    plt.plot(sol.t, sol.y[6],label='Top')
    plt.plot(sol.t, sol.y[7],label='Middle')
    plt.plot(sol.t, sol.y[8],label='Bottom')
    plt.title('Nitrate by Layer')
    plt.xlabel('Time (days)')
    plt.ylabel('Concentration (mg/L)')
    plt.legend() 
    return


@app.cell(hide_code=True)
def _(mo):
    mo.md(r"""
    ---
    ## Main Takeaways

    Our group was able to build a simplified 3-layer CSTR model for Baltimore Harbor.

    The model includes:

    - Monthly water-quality data for DO, chlorophyll, nitrate, salinity, and temperature
    - Hydraulic volume estimates for the top, middle, and bottom layers
    - An ODE model for dissolved oxygen, algae biomass, and nitrate

    We were able to adjust the parameters to match our expectations of what the data should look like

    With additional time, we could further refine our model by adding additional parameters for real-world behavior such as algal growth based on lighting condition and DO and nutrient exchange with sediment. Furthermore, the model could be fit to the real world data to better adjust the fitting parameters. We were able to put together a larger proof of concept using generative AI that we will briefly discuss in our presentation.
    """)
    return


if __name__ == "__main__":
    app.run()
