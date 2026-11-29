function [V_cc, P_bar, T_C, ds] = cycle_path(c, p)
%CYCLE_PATH  Points along the air-standard Diesel cycle for plotting.
%   c : struct returned by air_cycle
%   p : same parameter struct used by air_cycle
%   Outputs: volume [cc], pressure [bar], temperature [deg C], entropy change [kJ/kg/K]
r  = c.r;  V1 = p.Vd*r/(r-1);  V2 = V1/r;  V3 = c.rc*V2;
P2 = p.P1*r^p.k;
cv = p.cp - p.R;

% P-V path: 1-2 isentropic, 2-3 isobaric, 3-4 isentropic, 4-1 isochoric
v12 = linspace(V1, V2, 60);  p12 = p.P1*(V1./v12).^p.k;
v23 = linspace(V2, V3, 30);  p23 = P2*ones(1,30);
v34 = linspace(V3, V1, 60);  p34 = P2*(V3./v34).^p.k;
V_cc  = [v12 v23 v34 V1]*1e6;
P_bar = [p12 p23 p34 p.P1]/100;

% T-s path (entropy relative to state 1)
T23 = linspace(c.T2, c.T3, 40);  s23 = p.cp*log(T23/c.T2);
T41 = linspace(c.T4, p.T1, 40);  s41 = s23(end) + cv*log(T41/c.T4);
T_K = [p.T1, c.T2, T23, c.T3, c.T4, T41];
ds  = [0, 0, s23, s23(end), s23(end), s41];
T_C = T_K - 273.15;
end

%[appendix]{"version":"1.0"}
%---
