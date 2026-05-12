# /// script
# requires-python = ">=3.13"
# dependencies = [
#     "cycler>=0.12.1",
#     "marimo>=0.23.3",
#     "numpy>=2.4.4",
#     "pandas>=3.0.2",
# ]
# ///

import marimo

__generated_with = "0.23.5"
app = marimo.App(width="medium")


@app.cell
def _():
    import marimo as mo

    return


@app.cell
def _():
    import pandas as pd
    import numpy as np
    import matplotlib as mp
    import matplotlib.pyplot as plt


    return np, pd, plt


@app.cell
def _(pd, plt):
    # Aquarium Bottom/Surface

    B = pd.read_csv('AquariumB.csv')
    S = pd.read_csv('AquariumS.csv')

    start_timeA = pd.Timestamp(2016, 1, 1, 0, 0, 0)
    end_timeA   = pd.Timestamp(2026, 1, 1, 0, 0, 0)

    B['DateTime'] = pd.to_datetime(B['DateTime'], format='%m/%d/%y %H:%M')
    S['DateTime'] = pd.to_datetime(S['DateTime'], format='%m/%d/%y %H:%M')

    idxB = (
        (B['DateTime'] >= start_timeA) &
        (B['DateTime'] <= end_timeA) &
        (B['DateTime'].dt.hour == 12) &
        (B['DateTime'].dt.minute == 0)
    )

    idxS = (
        (S['DateTime'] >= start_timeA) &
        (S['DateTime'] <= end_timeA) &
        (S['DateTime'].dt.hour == 12) &
        (S['DateTime'].dt.minute == 0)
    )

    figA, axs = plt.subplots(2, 1, figsize=(10, 8))

    # DO plot

    axs[0].scatter(
        S.loc[idxS, 'DateTime'],
        S.loc[idxS, 'DO_pctSat'],
        s=5,
        label='surface'
    )

    axs[0].scatter(
        B.loc[idxB, 'DateTime'],
        B.loc[idxB, 'DO_pctSat'],
        s=5,
        label='bottom'
    )

    axs[0].set_xlabel('Time')
    axs[0].set_ylabel('DO (%sat)')
    axs[0].set_title('Dissolved Oxygen vs Time')
    axs[0].legend()

    # Chlorophyll plot
    axs[1].scatter(
        S.loc[idxS, 'DateTime'],
        S.loc[idxS, 'Chl_ug/L'],
        s=5,
        c='lightgreen',
        label='surface'
    )

    axs[1].scatter(
        B.loc[idxB, 'DateTime'],
        B.loc[idxB, 'Chl_ug/L'],
        s=5,
        c='green',
        label='bottom'
    )

    axs[1].set_xlabel('Time')
    axs[1].set_ylabel('CHLA (ug/L)')
    axs[1].set_title('Chlorophyll vs Time')
    axs[1].legend()

    plt.tight_layout()
    plt.show()
    return


@app.cell
def _(pd, plt):
    # Masonville Cove

    D = pd.read_csv('Masonville.csv')
    start_time = pd.Timestamp(2021, 4, 1)
    end_time   = pd.Timestamp(2021, 6, 1)

    D['DateTime'] = pd.to_datetime(D['DateTime'], format='%m/%d/%y %H:%M')

    idxD = (
    (D['DateTime'] >= start_time) &
    (D['DateTime'] <= end_time)
    )

    fig, ax1 = plt.subplots(figsize=(10, 5))

    ax1.scatter(
    D.loc[idxD, 'DateTime'],
    D.loc[idxD, 'DO_pctSat'],
    s=3
    )

    ax1.set_xlabel('Time')
    ax1.set_ylabel('DO (%sat)')
    ax1.set_title('DO and Chlorophyll vs Time')

    ax2 = ax1.twinx()

    ax2.scatter(
    D.loc[idxD, 'DateTime'],
    D.loc[idxD, 'Chl_ug/L'],
    s=3,
    color='green',
    alpha=0.5
    )

    ax2.set_ylabel('CHLA (ug/L)')

    plt.show()
    return


@app.cell
def _(np, pd):
    # Harbor Water Quality

    fn = 'MonthlyHarbor.csv'

    data = pd.read_csv(fn)

    data['SampleDate'] = pd.to_datetime(data['SampleDate'])

    iyr = 2021
    fyr = 2022

    depth1 = 0
    depth2 = 20


    def getData(iyr, fyr, param, topdepth, bottomdepth, t):
        mask = (
            (t['Parameter'] == param) &
            (t['Depth'] > topdepth) &
            (t['Depth'] <= bottomdepth) &
            (t['SampleDate'].dt.year >= iyr) &
            (t['SampleDate'].dt.year <= fyr)
        )
        filtered = t.loc[mask].copy()
        filtered = filtered.sort_values(by='SampleDate')
    
        dates_sorted = filtered['SampleDate'].to_numpy()
        vals_sorted = filtered['MeasureValue'].to_numpy()
        depths_sorted = filtered['Depth'].to_numpy()

        return dates_sorted, vals_sorted, depths_sorted

    # get datasets
    d0, v0, D0 = getData(iyr, fyr, 'CHLA', depth1, depth2, data)

    d1, v1, D1 = getData(iyr, fyr, 'DO', depth1, depth2, data)

    d2, v2, D2 = getData(iyr, fyr, 'NO3F', depth1, depth2, data)

    d5, v5, D5 = getData(iyr, fyr, 'WTEMP', 0, 0.5, data)

    # remove duplicates
    d5u, idx = np.unique(d5, return_index=True)
    v5u = v5[idx]

    # convert datetimes for interpolation
    d5u_num = pd.to_datetime(d5u).astype(np.int64)
    d1_num = pd.to_datetime(d1).astype(np.int64)

    DOpercent_sat = np.zeros(len(d1))

    for i in range(len(d1)):
        temp = np.interp(d1_num[i], d5u_num, v5u)

        DOsat = 10.09901 * np.exp(-0.039219 * temp) + 4.483434

        DOpercent_sat[i] = v1[i] / DOsat
    return D0, D1, D2, DOpercent_sat, d0, d1, d2, v0, v2


@app.cell
def _(D0, d0, plt, v0):
    # Chlorophyll
    plt.figure(figsize=(8, 5))

    sc1 = plt.scatter(
    d0,
    D0,
    c=v0,
    s=20
    )

    plt.title('Chlorophyll')
    plt.colorbar(sc1)

    plt.show()
    return


@app.cell
def _(D1, DOpercent_sat, d1, plt):
    # DO percent saturation
    plt.figure(figsize=(8, 5))

    sc2 = plt.scatter(
    d1,
    D1,
    c=DOpercent_sat,
    s=20
    )

    plt.title('Dissolved oxygen (%sat)')
    plt.colorbar(sc2)

    plt.show()
    return


@app.cell
def _(D2, d2, plt, v2):
    # Nitrate
    plt.figure(figsize=(8, 5))

    sc3 = plt.scatter(
    d2,
    D2,
    c=v2,
    s=40
    )

    plt.gca().invert_yaxis()

    plt.title('Nitrate concentration (mg/L)')
    plt.ylabel('Depth (m)')
    plt.colorbar(sc3)

    plt.show()
    return


if __name__ == "__main__":
    app.run()
