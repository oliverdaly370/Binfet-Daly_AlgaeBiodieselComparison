# Binfet-Daly_AlgaeBiodieselComparison
Comprehensive Analysis of Biodiesel made from Algae

# Summary
Utilizing a modular MATLAB computational model based on scientific research, the analysis bridges biomass cultivation, lipid extraction, and direct transesterification with air-standard Diesel cycle performance. To aid in optimization it sweeps  across a compression ratio (CR) from 15:1 to 19:1 for the thermodynamic cycle. Alongside the conventional diesel, biodiesel from five different strains of algae were analyzed: Chlorella vulgaris ESP-31, Navicula sphaerophora, Botryococcus braunii, Spirulina sp., and Scenedesmus obliquus. Thermodynamic modeling at an equivalent compression ratio, motor speed, and fuel mass, revealed pure biodiesel will reduce net cycle work (12.1%  to 18.8%) and peak combustion temperature. Additionally since microalgae biodiesels possess lower heating values (34.00 to 37.75MJ/kg) compared to normal diesel (LHV=42.50MJ/kg) it requires more fuel for the same energy output. 

# Computational Architecture
To evaluate the trade-offs across biomass procurement, fuel conversion, and engine performance, a computational model was created in MATLAB (AlgaeBasedBiodieselComprehensiveAnalysis.m). The code was organized into a main script coupled with two external cycle solvers (air_cycle.m and cycle_path.m) to separate thermodynamic engine calculations from those for the biodiesel production. The model runs through the following steps. 

## Engine and Fuel Data Initialization: 
First, the model defines a baseline engine geometry and intake conditions. These include initial temperature (T1=291.15K), initial pressure (P1=101.325kPa), stroke volume (Vd=550cm3), compression ratio (r0=17.5), and engine speed (1,500rpm). It then builds a fuel library containing lower heating values (LHV), densities, and cetane numbers gathered from published literature for conventional diesel and the five selected microalgae strains 

## Baseline Operating Point Calibration: 
Next, the model establishes a reference cutoff ratio (rc) and baseline heat addition (Qin,base) using conventional petroleum diesel at a baseline compression ratio of r0=17.5 and a reference exhaust temperature of T4=673.15K.
Downstream Thermodynamic Sweep (air_cycle.m): Using the calibrated baseline, the solver evaluates all six fuels across nine compression ratios (r[15.0,19.0] in increments of 0.5) under two operating conditions: equal fuel mass injected per cycle (mf,diesel), and equal heat energy input per cycle (Qin,base). For each point, air_cycle.m computes state temperatures (T2, T3, T4), cutoff ratio (rc), ideal thermal efficiency (th), and net work per cycle (Wnet), while the main script calculates ideal brake-specific fuel consumption (g/kWh) and a relative emissions, through NOx formation that is calibrated to published Diesel-RK simulation data.

## Upstream Process and Monte Carlo Simulation: 
To examine the cultivation and processing trade-offs, this block models biomass growth, lipid extraction, and methanol transesterification across six cultivation scenarios comparing open raceway ponds and closed photobioreactors (PBRs). It calculates volumetric biodiesel yield and unit fuel cost, runs a one-at-a-time open-pond sensitivity sweep, performs a 20,000-trial Monte Carlo simulation across literature parameter ranges for both open-pond and PBR systems, and optimizes reactor selection for a 2,000 engine-hour fuel target.

# Note on AI Usage
This project was developed using AI for assistance with scoping, code structure, and syntax. All data was retrieved from published scientific articles and manuscripts and given to AI for usage and leftover unknown variables were filled with assumptions. All equations, results, graphs, and any assumptions made were verified for validity and understanding. The guiding principle for this project was to utilize knowledge learned in class to the greatest extent, and researching outside knowledge before implementation into the code.
