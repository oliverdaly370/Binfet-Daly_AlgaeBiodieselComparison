function s = air_cycle(r, Qin, p)
%AIR_CYCLE  Air-standard Diesel cycle for one cylinder, one cycle.
%   r   : compression ratio
%   Qin : heat added per cycle [kJ]
%   p   : struct with fields T1 [K], k, cp [kJ/kg/K], R [kJ/kg/K], P1 [kPa], Vd [m^3]
%   T4 is an OUTPUT (it is not an input).
V1  = p.Vd*r/(r-1);                       % bottom-dead-centre volume [m^3]
ma  = (p.P1*1e3*V1)/(p.R*1e3*p.T1);       % air mass per cycle [kg]
T2  = p.T1*r^(p.k-1);                     % isentropic compression
T3  = T2 + Qin/(ma*p.cp);                 % constant-pressure heat addition
rc  = T3/T2;                              % cutoff ratio
eta = 1 - r^(1-p.k)*(rc^p.k - 1)/(p.k*(rc - 1));
T4  = T3*(rc/r)^(p.k-1);                  % isentropic expansion
s = struct('r',r,'ma',ma,'T2',T2,'T3',T3,'T4',T4,'rc',rc,'eta',eta,'W',eta*Qin,'Qin',Qin);
end

%[appendix]{"version":"1.0"}
%---
