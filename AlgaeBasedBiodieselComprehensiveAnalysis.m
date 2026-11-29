%% ALGAE BIODIESEL vs DIESEL  -  air-standard Diesel cycle, upstream chain, cost/time
% Run this script (needs air_cycle.m and cycle_path.m in the same folder).
% Source tags:  [P] Binfet & Daly pseudocode      [B] Pandey 2024 (biodiesel review)
%               [A] Kumar 2025 (algae review)     [D] Abbas 2026 (Diesel-RK / WTO paper)
%               [R] Munimathan 2024 (RCCI paper)  [E] Boopathi 2023 (emission paper)
%               [U] USDA exhaust temperature report

%% Inputs NOT taken from the sources and assumptions made are tagged [X]
% - air properties k = 1.4, cp = 1.005, R = 0.287 kJ/kg/K and 1 atm intake pressure
% - latent heat of water 2.44 MJ/kg, atomic masses and methyl ester formulas (HHV -> LHV)
% - combustion efficiency = 1.0; no heat-transfer or friction losses (ideal efficiency ~64 % vs ~34 % measured BTE in [D])
% - fuel densities default to 870 kg/m^3 where a strain-specific value is not in the sources
% - literature calorific values in [A]/[R] do not state HHV or LHV; they are treated as comparable with the 42.5 MJ/kg diesel value
% - cost per kg for non-C. vulgaris strains is not available; the strain comparison uses engine performance only
clear; clc; close all;
outdir = fullfile(pwd, 'matlab_output2');
if ~exist(outdir, 'dir'), mkdir(outdir); end

%% ---------------- engine and cycle inputs
T1       = 18 + 273.15;     % K        [P]
T4_given = 400 + 273.15;    % K        [P] used only to set the baseline cutoff ratio
r0       = 17.5;            % -        [P], [D], [R]
Vd       = 550e-6;          % m^3      [P]  (note [D] TAF-1 87.5x110 mm = 661 cc)
rpm      = 1500;            % rpm      [D], [R], [E]
r_vec    = 15:0.5:19;       % CR sweep [D]
p = struct('T1',T1,'k',1.4,'cp',1.005,'R',0.287,'P1',101.325,'Vd',Vd);   % [X] air properties
cyc_per_s = rpm/120;        % 4-stroke
HFG = 2.44;                 % MJ/kg latent heat of water [X]

%% ---------------- fuel energy
% Chlorella vulgaris FAME profile from [P], normalised
HHV_C16 = 38.3;  HHV_C18 = 39.22;                 % MJ/kg [P]
w16 = 33.72/(33.72+22.82);  w18 = 1 - w16;        % [P] normalised
mC = 12.011; mH = 1.008; mO = 15.999;             % [X] atomic masses
H_C16 = 34*mH/(17*mC + 34*mH + 2*mO);             % methyl palmitate C17H34O2
H_C18 = 36*mH/(19*mC + 36*mH + 2*mO);             % methyl oleate    C19H36O2
LHV_C16 = HHV_C16 - 9*H_C16*HFG;
LHV_C18 = HHV_C18 - 9*H_C18*HFG;
LHV_cv  = w16*LHV_C16 + w18*LHV_C18;              % C. vulgaris biodiesel LHV

LHV_diesel = 42.5;                                % MJ/kg [A] Table 1 (agrees with [P] HHV 45.6 minus latent heat)
rho_diesel = 830;                                 % kg/m^3 [D]/[A]

% Scenedesmus obliquus: B100 LHV inferred from the B20/B30/B40 values in [A] Table 2
xb = [0.20 0.30 0.40];  Lb = [41.2 40.7 39.4];
LHV_sc = mean((Lb - (1-xb)*LHV_diesel)./xb);

% fuel library: name, strain, LHV (MJ/kg), density (kg/m^3), cetane (NaN if not given), source
lib = {
 'C. vulgaris',        'Chlorella vulgaris ESP-31 (FAME profile)',  LHV_cv,  870, NaN, '[P] FAME profile, HHV->LHV';
 'N. sphaerophora',    'Naviculla sphaerophora',                    37.0,    875, 50,  '[A] Table 2 (Arunprasad 2020)';
 'B. braunii',         'Botryococcus braunii',                      36.0,    890, 52,  '[A] Table 2 (Srinivasa Rao 2022)';
 'Spirulina',          'Spirulina sp.',                             34.0,    870, NaN, '[R] text: biodiesel CV 34 MJ/kg';
 'S. obliquus',        'Scenedesmus obliquus (inferred from blends)', LHV_sc, 870, NaN,'[A] Table 2 (Sakthimurugan 2023), inferred';
 'C. vulgaris (meas.)','Chlorella vulgaris methyl ester (measured)', 39.54, 888, 39,  '[A] Table 2 (Subburayalu 2024)';
 'Algae (n/s) [E]',    'Algae oil biodiesel, species not stated',    31.0,   886, NaN, '[E] Table 1';
 'Algae (n/s) [A]',    'Algae biodiesel B100, species not stated',   30.88,  880, 46,  '[A] Table 2 (Subramaniam 2020)';
};
sel = [1 2 3 4 5];                 % <-- choose any 5 rows of lib (e.g. [1 2 3 4 6])
nF  = numel(sel);
fname   = [{'Diesel (control)'}; lib(sel,1)];
fstrain = [{'Diesel (control)'}; lib(sel,2)];
LHV_all = [LHV_diesel; cell2mat(lib(sel,3))];
rho_all = [rho_diesel; cell2mat(lib(sel,4))];
cols = [0 0 0; 0.00 0.45 0.74; 0.85 0.33 0.10; 0.93 0.69 0.13; 0.49 0.18 0.56; 0.47 0.67 0.19];

%% ---------------- baseline operating point (diesel, r0)
rc_base = (T4_given/T1)^(1/p.k);                   % T4 = T1*rc^k
V1_0    = Vd*r0/(r0-1);
ma0     = (p.P1*1e3*V1_0)/(p.R*1e3*T1);
T2_0    = T1*r0^(p.k-1);
Qin_base = ma0*p.cp*T2_0*(rc_base-1);              % kJ per cycle
mf_diesel = Qin_base/(LHV_diesel*1e3);             % kg fuel per cycle (combustion eff. = 1)

%% ---------------- downstream sweep (all fuels x CR)
nR = numel(r_vec);
etaB = zeros(nF+1,nR); WB = etaB; rcB = etaB; T3B = etaB; T4B = etaB;     % equal FUEL MASS
etaE = zeros(nF+1,nR); mfE = etaE; gkWh = etaE; T3E = etaE;               % equal ENERGY
for i = 1:nF+1
  for j = 1:nR
    c = air_cycle(r_vec(j), mf_diesel*LHV_all(i)*1e3, p);
    etaB(i,j) = c.eta; WB(i,j) = c.W*1e3; rcB(i,j) = c.rc; T3B(i,j) = c.T3; T4B(i,j) = c.T4;
    cE = air_cycle(r_vec(j), Qin_base, p);
    etaE(i,j) = cE.eta; T3E(i,j) = cE.T3;
    mfE(i,j)  = Qin_base/(LHV_all(i)*1e3);                      % kg per cycle
    gkWh(i,j) = mfE(i,j)*1e3/(cE.W/3600);                       % ideal g/kWh at equal power
  end
end
% NOx index: exp(-38020/T3) from [D] eq. 14, one factor calibrated to [D] +21.9 % (CR 15 -> 19)
raw   = exp(-38020/T3E(1,end))/exp(-38020/T3E(1,1));
alpha = log(2973.7/2438.2)/log(raw);                            % [D] 2438.2 -> 2973.7 ppm
j0    = find(r_vec == r0);
NOx_idx = exp(alpha*(-38020./T3E))./exp(alpha*(-38020/T3E(1,j0)));

%% ---------------- upstream chain and cost  ([P] processes 1-3, [B] cost data)
ext = 0.848;  yld = 0.969;                         % [P] lipid extraction, direct transesterification
Cb_pond = 494;  Cb_PBR = 1737;                     % \$/ton dry biomass [B] sec 7
share   = 0.87;                                    % cultivation share of total cost [B] (US DoE 2015)
rho_bio = 0.87;                                    % kg/L  ([A] range 860-883)
GAL = 3.785;
mkt_diesel18 = 3.24/GAL;  mkt_bio18 = 3.55/GAL;  mkt_B20_23 = 4.42/GAL;  mkt_B100_23 = 4.86/GAL;  % \$/L [B]
T_trans = 35/60/24;                                % d, 35 min direct transesterification [P]

% scenarios: name, biomass prod (mg/L/d), lipid prod (mg/L/d), system, caveat
sc = {
 'C. vulgaris ESP-31, photobioreactor',        250,     56.2,  'PBR',  '';
 'C. vulgaris ESP-31, open pond*',             250,     56.2,  'pond', '*productivity assumed equal to PBR';
 'C. vulgaris light-optimised, PBR*',          250,    128.0,  'PBR',  '*lipid from OW01 strain, biomass from ESP-31';
 'C. vulgaris light-optimised, open pond*',    250,    128.0,  'pond', '*as above';
 'Chlorella sp. (glycerol), PBR*',             446.5,  165.15, 'PBR',  '*carbon-source cost not in sources';
 'C. protothecoides (heterotrophic)*',        1656.25, 687.5,  'PBR',  '*lab flasks; carbon-source cost not in sources';
};
nS = size(sc,1);
yield_m3d = zeros(nS,1); cost_kg = zeros(nS,1); isPBR = false(nS,1);
for q = 1:nS
  pr = sc{q,2}; lp = sc{q,3};
  isPBR(q) = strcmp(sc{q,4}, 'PBR');
  Cb = Cb_pond; if isPBR(q), Cb = Cb_PBR; end
  yield_m3d(q) = pr*(lp/pr)*ext*yld/1000;                 % kg biodiesel / m^3 culture / day
  cost_kg(q)   = Cb/1000/((lp/pr)*ext*yld)/share;         % \$/kg biodiesel
end
cost_L = cost_kg*rho_bio;

% engine demand: ideal-cycle fuel for ENGINE_HOURS of running at equal energy
ENGINE_HOURS = 2000;
mh_diesel = mf_diesel*cyc_per_s*3600;                      % kg/h
mh_all    = Qin_base./(LHV_all*1e3)*cyc_per_s*3600;        % kg/h per fuel (equal energy)
M_target  = mh_all(2)*ENGINE_HOURS;                        % kg of C. vulgaris biodiesel

% upstream sweep: lipid fraction x extraction yield (pond \$/L), base transesterification yield
lf_v = linspace(0.20, 0.50, 31);  ex_v = linspace(0.275, 0.92, 31);
[LF, EX] = meshgrid(lf_v, ex_v);
costSweep = Cb_pond/1000./(LF.*EX*yld)/share*rho_bio;
% tornado (one parameter at a time, open pond)
lo = [95 0.20 0.275 0.759];  hi = [850 0.50 0.92 1.00];    % [B] ranges
nm = {'Biomass productivity (95-850 mg/L/d)','Lipid fraction (20-50 %)', ...
      'Lipid extraction (27.5-92 %)','Transesterification (75.9-100 %)'};
base = [250 56.2/250 ext yld];
yfun = @(v) v(1)*v(2)*v(3)*v(4)/1000;
cfun = @(v) Cb_pond/1000/(v(2)*v(3)*v(4))/share*rho_bio;
tor_c = zeros(4,2);  tor_y = zeros(4,2);
for q = 1:4
  vlo = base; vlo(q) = lo(q);  vhi = base; vhi(q) = hi(q);
  tor_c(q,:) = [cfun(vlo) cfun(vhi)];  tor_y(q,:) = [yfun(vlo) yfun(vhi)];
end
% Monte Carlo over the same sourced ranges
rng(1);  N = 20000;
Pm = lo(1) + (hi(1)-lo(1))*rand(N,1);  LFm = lo(2) + (hi(2)-lo(2))*rand(N,1);
EXm = lo(3) + (hi(3)-lo(3))*rand(N,1); YLm = lo(4) + (hi(4)-lo(4))*rand(N,1);
mc_y = Pm.*LFm.*EXm.*YLm/1000;
mc_cP = Cb_pond/1000./(LFm.*EXm.*YLm)/share*rho_bio;
mc_cB = Cb_PBR /1000./(LFm.*EXm.*YLm)/share*rho_bio;
vars = [Pm LFm EXm YLm];  mc_corr = zeros(1,4);
[~, iy] = sort(mc_y);  ry = zeros(N,1);  ry(iy) = (1:N)';
for q = 1:4
  [~, ix] = sort(vars(:,q));  rx = zeros(N,1);  rx(ix) = (1:N)';
  cm = corrcoef(rx, ry);  mc_corr(q) = cm(1,2);                % Spearman rank correlation
end
xs_p = sort(mc_cP);  p05 = xs_p(round(0.05*N));  p95 = xs_p(round(0.95*N));

% cost-time optimisation: cheapest scenario that meets a deadline within a volume cap
deadlines = [7 14 30];  Vcaps_m3 = [100 1000 10000];       % days, m^3
opt = [];                                                  % rows: D, Vcap, scenario, Vreq, total cost
for D = deadlines
  for Vc = Vcaps_m3
    Vreq = M_target./(yield_m3d*(D - T_trans));            % m^3 of culture needed
    ok = Vreq <= Vc;
    tot = cost_kg*M_target;
    tot(~ok) = Inf;
    [best, ib] = min(tot);
    opt = [opt; D Vc ib Vreq(ib) best]; %#ok<AGROW>
  end
end

%% ---------------- console report
fprintf('\n=== FUEL ENERGY (LHV) ===\n');
for i = 1:nF+1
  fprintf('%-20s %-46s LHV %6.2f MJ/kg  fuel mass at equal energy %6.1f g/h (%+5.1f %%)\n', ...
    fname{i}, fstrain{i}, LHV_all(i), mh_all(i)*1e3, (mh_all(i)/mh_all(1)-1)*100);
end
fprintf('\nBaseline: rc = %.3f (from T4 = 400 C), Qin = %.1f J/cycle, ideal diesel %.0f g/h\n', rc_base, Qin_base*1e3, mh_diesel*1e3);
fprintf('\n=== AT r = %.1f, EQUAL FUEL MASS ===\n', r0);
fprintf('%-20s %8s %10s %8s %8s %9s %9s\n', 'Fuel','eta','W (J)','rc','T3 (C)','T4 (C)','dW (%)');
for i = 1:nF+1
  fprintf('%-20s %8.4f %10.1f %8.3f %8.0f %9.0f %+9.1f\n', fname{i}, etaB(i,j0), WB(i,j0), rcB(i,j0), ...
    T3B(i,j0)-273.15, T4B(i,j0)-273.15, (WB(i,j0)/WB(1,j0)-1)*100);
end
fprintf('Ideal power at %d rpm: diesel %.2f kW\n', rpm, WB(1,j0)*cyc_per_s/1000);
fprintf('Exhaust T4 reference: USDA tailpipe gas 757 F = %.0f C [U]; RCCI/other engines EGT 320-352 C [R]\n', (757-32)*5/9);
fprintf('\nNOx index calibration factor alpha = %.3f (fits [D] +21.9 %% CR 15->19). Equal-energy NOx index is fuel-independent;\n', alpha);
fprintf('literature algae-blend NOx change (no additives): about +2.4 to +8.4 %% [A] Table 3.\n');
fprintf('\n=== UPSTREAM / COST (base: C. vulgaris, extraction %.1f %%, yield %.1f %%) ===\n', ext*100, yld*100);
for q = 1:nS
  fprintf('%-42s %7.3f kg/m3/d   \$%5.2f/L   %s\n', sc{q,1}, yield_m3d(q), cost_L(q), sc{q,5});
end
fprintf('Monte Carlo open-pond cost \$/L: median %.2f, 5-95 %% = %.2f - %.2f;  PBR median %.2f\n', ...
  median(mc_cP), p05, p95, median(mc_cB));
fprintf('Spearman vs yield: productivity %.2f, lipid fraction %.2f, extraction %.2f, transesterification %.2f\n', mc_corr);
fprintf('Market \$/L: diesel 2018 %.2f, biodiesel 2018 %.2f, B20 2023 %.2f, B99-100 2023 %.2f\n', mkt_diesel18, mkt_bio18, mkt_B20_23, mkt_B100_23);
fprintf('\n=== COST-TIME OPTIMISATION: %d engine-hours = %.0f kg biodiesel ===\n', ENGINE_HOURS, M_target);
for q = 1:size(opt,1)
  if isinf(opt(q,5)), s = 'none feasible'; else, s = sc{opt(q,3),1}; end
  fprintf('deadline %2d d, cap %6d m3 -> %-42s V needed %9.1f m3, total \$%9.0f\n', opt(q,1), opt(q,2), s, opt(q,4), opt(q,5));
end
fprintf('\nLiterature BTE changes for algae biodiesel: -5 %% [R], -6.7 %% (B30) and -10.4 %% (B15-30) [A].\n');
fprintf('Ideal-cycle work drop at equal fuel mass (B100 range): %.1f to %.1f %%.\n', ...
  min((WB(2:end,j0)/WB(1,j0)-1)*100), max((WB(2:end,j0)/WB(1,j0)-1)*100));

%% ---------------- FIGURE 1: P-V overlays (each strain over diesel)
figure('Position',[50 50 1250 760],'Color','w');
for i = 2:nF+1
  subplot(2,3,i-1); hold on; grid on;
  cd_ = air_cycle(r0, mf_diesel*LHV_all(1)*1e3, p);
  ci_ = air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p);
  [v,pp] = cycle_path(cd_, p);  plot(v, pp, 'k-', 'LineWidth', 2);
  [v,pp] = cycle_path(ci_, p);  plot(v, pp, '-', 'Color', cols(i,:), 'LineWidth', 2);
  title(fname{i}, 'FontSize', 10);
  xlabel('Cylinder volume (cc)'); ylabel('Pressure (bar)');
  legend({'Diesel (control)', fname{i}}, 'Location', 'northeast', 'FontSize', 8);
end
subplot(2,3,6); hold on; grid on;
for i = 1:nF+1
  [v,pp] = cycle_path(air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p), p);
  plot(v, pp, '-', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1));
end
title('All five strains with diesel', 'FontSize', 10); xlabel('Cylinder volume (cc)'); ylabel('Pressure (bar)');
legend(fname, 'FontSize', 7, 'Location', 'northeast');
annotation('textbox',[0.2 0.955 0.6 0.04],'String','Pressure-Volume Cycles', ...
  'EdgeColor','none','HorizontalAlignment','center','FontSize',13,'FontWeight','bold');
print('-dpng','-r150', fullfile(outdir,'fig1_PV_overlays.png'));

%% ---------------- FIGURE 1: P-V overlays (each strain over diesel)
figure('Position',[50 50 1550 900],'Color','w');
tiledlayout(2,3,'TileSpacing','compact','Padding','compact');

cd_base = air_cycle(r0, mf_diesel*LHV_all(1)*1e3, p);

for i = 2:nF+1
    nexttile;
    hold on;
    grid on;

    ci_ = air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p);

    [v,pp] = cycle_path(cd_base, p);
    plot(v, pp, 'k-', 'LineWidth', 2);

    [v,pp] = cycle_path(ci_, p);
    plot(v, pp, '-', 'Color', cols(i,:), 'LineWidth', 2);

    title(fname{i}, 'FontSize', 9);
    xlabel('Cylinder volume (cc)');
    ylabel('Pressure (bar)');
    legend({'Diesel (control)', fname{i}}, 'Location', 'northeast', 'FontSize', 8);
end

nexttile;
hold on;
grid on;
for i = 1:nF+1
    [v,pp] = cycle_path(air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p), p);
    plot(v, pp, '-', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1));
end
title('All five strains with diesel', 'FontSize', 10);
xlabel('Cylinder volume (cc)');
ylabel('Pressure (bar)');
legend(fname, 'FontSize', 7, 'Location', 'northeast');

sgtitle('Pressure-Volume Cycles', 'FontSize', 13, 'FontWeight', 'bold');

print('-dpng','-r150', fullfile(outdir,'fig1_PV_overlays.png'));

%% ---------------- FIGURE 2: T-s overlays
figure('Position',[50 50 1250 760],'Color','w');
for i = 2:nF+1
  subplot(2,3,i-1); hold on; grid on;
  cd_ = air_cycle(r0, mf_diesel*LHV_all(1)*1e3, p);
  ci_ = air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p);
  [~,~,T,s] = cycle_path(cd_, p);  plot(s, T, 'k-', 'LineWidth', 2);
  [~,~,T,s] = cycle_path(ci_, p);  plot(s, T, '-', 'Color', cols(i,:), 'LineWidth', 2);
  title(fname{i}, 'FontSize', 9);
  xlabel('Entropy change (kJ/kg/K)'); ylabel('Temperature (C)');
  legend({'Diesel (control)', fname{i}}, 'Location', 'southeast', 'FontSize', 8);
  xlim([-0.05,0.65])
end
subplot(2,3,6); hold on; grid on;
for i = 1:nF+1
  [~,~,T,s] = cycle_path(air_cycle(r0, mf_diesel*LHV_all(i)*1e3, p), p);
  plot(s, T, '-', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1));
end
title('All five strains with diesel', 'FontSize', 10); xlabel('Entropy change (kJ/kg/K)'); ylabel('Temperature (C)');
legend(fname, 'FontSize', 7, 'Location', 'southeast');
annotation('textbox',[0.2 0.955 0.6 0.04],'String','Temperature-Entropy Cycles', ...
  'EdgeColor','none','HorizontalAlignment','center','FontSize',13,'FontWeight','bold');
print('-dpng','-r150', fullfile(outdir,'fig2_Ts_overlays.png'));

%% ---------------- FIGURE 3: net work
figure('Position',[50 50 1200 480],'Color','w');
subplot(1,2,1); hold on; grid on;
for i = 1:nF+1
  plot(r_vec, WB(i,:), '-o', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1), 'MarkerSize', 4);
end
xlabel('Compression ratio'); ylabel('Net work per cycle (J)');
title('Net work per cycle vs compression ratio', 'FontSize', 11);
legend(fname, 'Location', 'southeast', 'FontSize', 8);
subplot(1,2,2); hold on; grid on;
b = bar(WB(:,j0)); b.FaceColor = 'flat'; b.CData = cols(1:nF+1,:);
set(gca, 'XTick', 1:nF+1, 'XTickLabel', fname, 'XTickLabelRotation', 30);
for i = 1:nF+1
  text(i, WB(i,j0)+4, sprintf('%+.1f%%', (WB(i,j0)/WB(1,j0)-1)*100), 'HorizontalAlignment','center','FontSize',9);
end
ylabel('Net work per cycle (J)'); ylim([0 max(WB(:,j0))*1.12]);
title(sprintf('Net work at CR %.1f: change vs diesel', r0), 'FontSize', 11);
print('-dpng','-r150', fullfile(outdir,'fig3_net_work.png'));

%% ---------------- FIGURE 4: efficiency
figure('Position',[50 50 1500 480],'Color','w');
subplot(1,3,1); hold on; grid on;
for i = 1:nF+1
  plot(r_vec, etaB(i,:)*100, '-o', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1), 'MarkerSize', 4);
end
xlabel('Compression ratio'); ylabel('Ideal thermal efficiency (%)');
title({'Ideal thermal efficiency vs compression ratio'}, 'FontSize', 11);
legend(fname, 'Location', 'southeast', 'FontSize', 8);
subplot(1,3,2); hold on; grid on;
b = bar(etaB(:,j0)*100); b.FaceColor = 'flat'; b.CData = cols(1:nF+1,:);
set(gca, 'XTick', 1:nF+1, 'XTickLabel', fname, 'XTickLabelRotation', 30);
for i = 1:nF+1, text(i, etaB(i,j0)*100+0.1, sprintf('%.2f%%', etaB(i,j0)*100), 'HorizontalAlignment','center','FontSize',9); end
ylim([min(etaB(:,j0))*100-2, max(etaB(:,j0))*100+1]); ylabel('Ideal thermal efficiency (%)');
title({sprintf('Efficiency at CR %.1f', r0)}, 'FontSize', 11);
subplot(1,3,3); hold on; grid on;
for i = 1:nF+1
  plot(r_vec, gkWh(i,:), '-o', 'Color', cols(i,:), 'LineWidth', 1.5 + (i==1), 'MarkerSize', 4)
end
xlabel('Compression ratio'); ylabel('Ideal fuel use (g/kWh)');
title({'Fuel needed per kWh of ideal work'}, 'FontSize', 11);
legend(fname, 'Location', 'northeast', 'FontSize', 8);
print('-dpng','-r150', fullfile(outdir,'fig4_efficiency.png'));

%% ---------------- FIGURE 5: cost (easier to read)
figure('Position',[50 50 1350 520],'Color','w');
[cs, ord] = sort(cost_L, 'descend');
subplot(1,2,1); hold on; grid on;
b = barh(1:nS, cs); b.FaceColor = 'flat';
cd1 = repmat([0.00 0.45 0.74], nS, 1);  cd1(isPBR(ord),:) = repmat([0.85 0.33 0.10], sum(isPBR), 1);  b.CData = cd1;
for q = 1:nS
    text(cs(q)+0.12, q, sprintf('$%.2f', cs(q)), 'VerticalAlignment','middle','FontSize',9);
end
set(gca, 'YTick', 1:nS, 'YTickLabel', sc(ord,1), 'FontSize', 8);
mk = [mkt_diesel18 mkt_B100_23]; mt = {'Diesel 2018 ($%.2f)','Biodiesel B99-100 2023 ($%.2f)'}; ls = {'--',':'}; ha = {'right','left'};
for m = 1:2
    plot([mk(m) mk(m)], [0.4 nS+0.6], ['k' ls{m}], 'LineWidth', 1.5);
    text(mk(m) + 0.05*(3-2*m), nS+0.45, sprintf(mt{m}, mk(m)), 'FontSize', 8, 'VerticalAlignment','bottom', 'HorizontalAlignment', ha{m});
end
xlabel('Estimated production cost ($ per litre of biodiesel)'); xlim([0 max(cs)*1.2]); ylim([0.4 nS+1.1]);
title({'Estimated cost to produce algae biodiesel'}, 'FontSize', 11);
subplot(1,2,2); hold on; grid on;
Vreq14 = M_target./(yield_m3d*(14 - T_trans));
[vs, ord2] = sort(Vreq14, 'descend');
b2 = barh(1:nS, vs); b2.FaceColor = 'flat';
cd2 = repmat([0.00 0.45 0.74], nS, 1);  cd2(isPBR(ord2),:) = repmat([0.85 0.33 0.10], sum(isPBR), 1);  b2.CData = cd2;
for q = 1:nS
    text(vs(q)*1.15, q, sprintf('%.0f m^3', vs(q)), 'VerticalAlignment','middle','FontSize',9);
end
set(gca, 'XScale','log', 'YTick', 1:nS, 'YTickLabel', sc(ord2,1), 'FontSize', 8);
xlim([min(vs)*0.6 max(vs)*8]);
xlabel('Culture volume needed (m^3, log scale)');
title({sprintf('Culture volume needed to make %d engine-hours of fuel in 14 days', ENGINE_HOURS)}, 'FontSize', 11);
print('-dpng','-r150', fullfile(outdir,'fig5_cost_and_time.png'));

%% ---------------- FIGURE 6: upstream sweep and sensitivity
figure('Position',[50 50 1300 480],'Color','w');
subplot(1,3,1);
contourf(LF*100, EX*100, min(costSweep, 15), 0:1:15); colorbar; hold on;
plot(56.2/250*100, ext*100, 'wp', 'MarkerFaceColor','r', 'MarkerSize', 12);
xlabel('Lipid fraction of biomass (%)'); ylabel('Lipid extraction yield (%)');
title({'Open-pond cost ($/L)'}, 'FontSize', 11);
subplot(1,3,2); hold on; grid on;
dc = tor_c - cost_L(2);  [~, o] = sort(max(abs(dc),[],2));
barh(1:4, dc(o,1), 'FaceColor',[0.85 0.33 0.10]); barh(1:4, dc(o,2), 'FaceColor',[0.00 0.45 0.74]);
set(gca,'YTick',1:4,'YTickLabel',nm(o),'FontSize',8); plot([0 0],[0.4 4.6],'k-');
xlabel('Change in cost ($/L) from base'); title({'What moves the cost most'}, 'FontSize', 11);
subplot(1,3,3); hold on; grid on;
histogram(mc_cP, 0:0.5:20, 'FaceColor',[0.00 0.45 0.74], 'FaceAlpha',0.6);
histogram(mc_cB, 0:0.5:20, 'FaceColor',[0.85 0.33 0.10], 'FaceAlpha',0.6);
yl = ylim; plot([mkt_B100_23 mkt_B100_23], yl, 'k--', 'LineWidth', 1.5);
xlabel('Cost ($/L)'); ylabel('Monte Carlo samples'); legend({'Open pond','PBR','Biodiesel 2023 market'}, 'FontSize', 8);
title('Cost uncertainty from sourced ranges', 'FontSize', 11);
print('-dpng','-r150', fullfile(outdir,'fig6_upstream_sweep.png'));

%% ---------------- CSV output
fid = fopen(fullfile(outdir,'downstream_sweep.csv'),'w');
fprintf(fid,'fuel,strain,CR,LHV_MJkg,eta_equalfuel,Wnet_J,rc,T3_C,T4_C,fuel_mg_per_cycle_equalenergy,g_per_kWh_ideal,NOx_index\n');
for i = 1:nF+1, for j = 1:nR
        fprintf(fid,'"%s","%s",%.1f,%.3f,%.5f,%.2f,%.4f,%.1f,%.1f,%.4f,%.2f,%.4f\n', fname{i}, fstrain{i}, r_vec(j), LHV_all(i), ...
            etaB(i,j), WB(i,j), rcB(i,j), T3B(i,j)-273.15, T4B(i,j)-273.15, mfE(i,j)*1e6, gkWh(i,j), NOx_idx(i,j));
end, end
fclose(fid);
fid = fopen(fullfile(outdir,'upstream_cost_scenarios.csv'),'w');
fprintf(fid,'scenario,system,biomass_mg_L_d,lipid_mg_L_d,kg_biodiesel_m3_d,cost_per_kg,cost_per_L,caveat\n');
for q = 1:nS
    fprintf(fid,'"%s",%s,%.2f,%.2f,%.4f,%.3f,%.3f,"%s"\n', sc{q,1}, sc{q,4}, sc{q,2}, sc{q,3}, yield_m3d(q), cost_kg(q), cost_L(q), sc{q,5});
end
fclose(fid);
fprintf('\nFigures and CSVs written to %s\n', outdir);

