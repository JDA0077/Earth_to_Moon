%% KENNEDY SPACE CENTER -> MOON, DIRECT. Real Moon and Sun, real dates, launch window, full navigation errors.
% Base MATLAB only, no toolboxes. Keep ephem_2027.csv (JPL DE421 Moon and Sun, hourly) in the same folder.
% Units: km, s. Axes: Earth-centred GCRF (inertial). Time t = UTC seconds since 2027-01-01 00:00.
clear; clc; close all
nMC = 0;             % set to 40 to also fly 40 missions with different random errors (takes a while)
doBudget = false;    % set to true to see which error source matters most
rng(1);

%% STEP 1  CONSTANTS
c.MUE = 398600.4418;  c.MUM = 4902.800066;  c.MUS = 1.32712440018e11;   % GM Earth, Moon, Sun [km^3/s^2]
c.RE = 6378.1363;  c.RM = 1737.4;  c.AU = 149597870.7;
c.J2 = 1.08262668e-3;                        % Earth's equatorial bulge
c.WE = 7.292115e-5;                          % Earth spin [rad/s]
c.SRP = 4.56e-6/1000*0.013*c.AU^2;           % sunlight pressure * (reflectivity*area/mass = 0.013 m^2/kg)
c.RP = c.RE + 185;  c.RL = c.RM + 100;       % parking orbit 185 km, lunar orbit 100 km
c.VC = sqrt(c.MUE/c.RP);  c.VL = sqrt(c.MUM/c.RL);
c.TAU = 86400;  c.DAY = 86400;  c.JD0 = 2461406.5;
c.AZ = [72 108];                             % range-safety limits used by Apollo at KSC [deg]
c.ASC = 700;  c.ANG = deg2rad(22);           % ascent: time and angle flown around Earth (assumed)
c.POLE = [0; -sind(23.4393); cosd(23.4393)]; % Moon's pole, close to ecliptic north

%% STEP 2  REAL MOON AND SUN  -> function eph interpolates this table
c.E = dlmread('ephem_2027.csv', ',');        % columns: t, Moon pos, Moon vel, Sun pos, Sun vel

%% STEP 3  GROUND SITES  -> function ecef2eci turns them with the real Earth
c.PAD = geodetic(28.627, -80.621);           % Launch Complex 39B, Kennedy Space Center, Florida
c.DSN = [-2353.621 -4641.341  3677.052;      % Goldstone 70 m antenna
          4849.093  -360.180  4115.109;      % Madrid
         -4460.895  2682.361 -3674.748]';    % Canberra (columns = stations)

%% STEP 4  ERRORS: EVERY NUMBER IS 1 SIGMA
S.ins = [2 2e-3];                            % rocket leaves us 2 km, 2 m/s off in each axis
S.tli = [5e-4 deg2rad(.05)];                 % moon burn: 0.05 % size, 0.05 deg direction
S.tcm = [5e-3 deg2rad(.5)];                  % small correction burns: 0.5 %, 0.5 deg
S.loi = [1e-3 deg2rad(.1)];                  % capture burn: 0.1 %, 0.1 deg
S.flr = 3e-6;                                % engine cut-off scatter 3 mm/s
S.gps = [.015 3e-5];                         % GPS near Earth: 15 m, 3 cm/s
S.rng = .003;  S.dop = 2e-7;  S.bias = .005; % DSN: 3 m range noise, 0.2 mm/s, 5 m constant range error
S.sta = 1e-4;  S.ut1 = 3e-4;  S.tropo = 1e-4;% station 10 cm, Earth rotation 0.3 ms, leftover air delay 10 cm
S.moon = .010; S.gm = 1e-7;                  % Moon position 10 m, Moon GM 1e-7
S.srp = .10;   S.emp = 1e-11;                % sunlight force 10 %, venting and leaks 1e-8 m/s^2
c.S = S;                                     % the filter always assumes this list

%% STEP 5  LAUNCH WINDOWS
scanDays = 2:61;                             % 3 Jan to 3 Mar 2027
best = scan(scanDays, c);
[~, o] = sort([best.dv] + [best.loi]);
fprintf('LAUNCH WINDOWS from Kennedy Space Center, azimuth 72-108 deg: cheapest days\n');
fprintf('  best lift-off (UTC)    flight   azimuth  leave Earth  enter orbit   total m/s\n');
for b = best(o(1:min(8, end)))
    fprintf('  %s  %4.1f d  %6.1f   %8.0f   %8.0f   %8.0f\n', utc(b.tl), b.tof/c.DAY, b.az, b.dv*1e3, b.loi*1e3, (b.dv + b.loi)*1e3);
end
x0 = best(o(1));  w = window(x0, c);
x0 = transfer(floor(mean(w)/60)*60, x0.tof, c);          % lift off in the middle of the window
fprintf('\nCHOSEN DAY  window opens %s UTC, closes %s UTC (EST = UTC - 5 h), %.0f min long\n', utc(w(1)), utc(w(2)), diff(w)/60);

%% STEP 6  AIM WITH ALL FORCES ON
D = design(x0, c);
fprintf('  lift-off   %s UTC, azimuth %.1f deg\n', utc(x0.tl), x0.az);
fprintf('  leave Earth orbit %s UTC after %.1f min in parking orbit, burn %.1f m/s\n', utc(D.t_tli), D.p(1)/60, D.p(2)*1e3);
fprintf('  reach Moon %s UTC, capture burn %.1f m/s, lowest point %.2f km\n', utc(D.ta), ...
        norm(capture(D.ta, D.yend, [0;0;0], c))*1e3, norm(D.yend(1:3) - eph(D.ta, c)) - c.RM);

%% STEP 7  WHY EVERY FORCE MATTERS: leave one out, see how far the arrival moves
t6 = D.ta - c.DAY/4;  ref = flow(D.t_tli, D.ytli, t6, c);  nm = {'Sun gravity', 'sunlight pressure', 'Earth''s bulge J2'};
fprintf('\nWHY EVERY FORCE MATTERS  position change 6 h before arrival if we ignore it\n');
for k = 1:3
    q = c;  if k == 1, q.MUS = 0; elseif k == 2, q.SRP = 0; else, q.J2 = 0; end
    y = flow(D.t_tli, D.ytli, t6, q);  fprintf('  %-18s %9.1f km\n', nm{k}, norm(y(1:3) - ref(1:3)));
end

%% STEP 8  FLY ONE MISSION WITH ALL ERRORS ON
n = fly(D, S, false, false, c);
fprintf('\nWITHOUT corrections after leaving Earth: closest point %.0f km from the surface instead of 100\n', n.before(1));
fprintf('\nFLIGHT with all errors on\n');
r = fly(D, S, true, true, c);
fprintf('  lowest point before capture %.2f km (plan 100) | corrections %.1f m/s | filter score %.2f (ideal 6)\n', r.before(1), r.tcm, r.nees);
fprintf('  FINAL LUNAR ORBIT  %.1f x %.1f km, inclination %.2f deg\n', r.orbit);

%% STEP 8b  SAVE THE FLIGHT FOR THE FILM
% N: flight, M: orbit after the last burn, U: where the ship would go without that burn. Rows: time, position, velocity.
tt = r.te(end) + (0:60:4*3600);  F.N = [D.t0, D.y0'; r.log(:,1:7)];  k = size(F.N, 1);  a = F.N(k,2:7)';  b = F.N(k-1,2:7)';  F.N(k,:) = [];
F.M = zeros(numel(tt), 7);  F.U = F.M;  F.M(1,:) = [tt(1), a'];  F.U(1,:) = [tt(1), b'];
for k = 2:numel(tt)
    a = flow(tt(k-1), a, tt(k), r.ct, r.ks, [0;0;0], r.dm);  b = flow(tt(k-1), b, tt(k), r.ct, r.ks, [0;0;0], r.dm);
    F.M(k,:) = [tt(k), a'];  F.U(k,:) = [tt(k), b'];
end
F.tl = x0.tl;  F.t0 = D.t0;  F.te = r.te;  F.dv = r.dvs;  F.before = r.before;  F.orbit = r.orbit;  F.tcm = r.tcm;  F.poserr = r.poserr;  F.err = r.log(:,[1 8 9]);
save('flight_moon.mat', 'F', '-v7');

%% STEP 9  MONTE CARLO (optional)
if nMC > 0
    A = zeros(nMC, 6);
    for k = 1:nMC, q = fly(D, S, true, false, c); A(k,:) = [q.before(1), q.tcm, q.poserr, q.orbit(1:2), q.nees]; end
    fprintf('\nMONTE CARLO, %d missions\n  arrival height %.2f +- %.2f km, worst %.2f to %.2f\n', nMC, mean(A(:,1)), std(A(:,1)), min(A(:,1)), max(A(:,1)));
    fprintf('  corrections mean %.1f, largest %.1f m/s | navigation error at arrival: median %.3f km\n', mean(A(:,2)), max(A(:,2)), median(A(:,3)));
    fprintf('  final orbit: lowest %.1f, highest %.1f km | filter score %.2f (ideal 6)\n', min(A(:,4)), max(A(:,5)), mean(A(:,6)));
end

%% STEP 10  ERROR BUDGET (optional): only one group switched on
if doBudget
    G = {'rocket insertion', {'ins'}; 'burn errors', {'tli','tcm','loi','flr'}; 'tracking noise and bias', {'gps','rng','dop','bias'};
         'station, air, Earth rotation', {'sta','ut1','tropo'}; 'Moon position and GM', {'moon','gm'}; 'sunlight and venting', {'srp','emp'}};
    fprintf('\nERROR BUDGET, 12 missions each\n');
    for g = 1:size(G, 1)
        Z = S;  for f = fieldnames(S)', Z.(f{1}) = 0*S.(f{1}); end          % everything off
        for f = G{g,2}, Z.(f{1}) = S.(f{1}); end                            % this group on
        A = zeros(12, 2);  for k = 1:12, q = fly(D, Z, true, false, c); A(k,:) = [q.before(1) - 100, q.tcm]; end
        fprintf('  %-30s arrival height error %7.3f km rms | corrections %6.2f m/s\n', G{g,1}, sqrt(mean(A(:,1).^2)), mean(A(:,2)));
    end
end

%% STEP 11  PLOTS
figure('Position', [60 60 1150 850]);  L = r.log;
subplot(2,2,1); plot([best.tl]/c.DAY + 1, ([best.dv] + [best.loi])*1e3, 'o-'); grid on
title('Cost of the best launch each day'); xlabel('day of year 2027'); ylabel('leave Earth + enter lunar orbit [m/s]');
subplot(2,2,2); tt = w(1)-5400:300:w(2)+5400; az = zeros(size(tt));
for k = 1:numel(tt), [~, az(k)] = plane(tt(k), eph(tt(k) + x0.tof + 7800, c), c); end
az(az < 40 | az > 140) = NaN;
plot((tt - x0.tl)/3600, az, 'LineWidth', 1.5); hold on; grid on; ylim([40 140]);
plot((tt([1 end]) - x0.tl)/3600, c.AZ([1 1]), 'k--', (tt([1 end]) - x0.tl)/3600, c.AZ([2 2]), 'k--');
title('Launch window (dashed = limits)'); xlabel('hours from planned lift-off'); ylabel('launch azimuth [deg]');
subplot(2,2,3); m = zeros(3, size(L,1)); for k = 1:size(L,1), m(:,k) = eph(L(k,1), c); end
h = unit(cross(m(:,1), m(:,end))); e1 = unit(m(:,end)); e2 = cross(h, e1);
plot(L(:,2:4)*e1/1e3, L(:,2:4)*e2/1e3, (m'*e1)/1e3, (m'*e2)/1e3, 0, 0, 'ko'); axis equal; grid on
legend('spacecraft', 'Moon', 'Earth', 'Location', 'southwest'); title('Path seen from Earth, Moon orbit plane'); xlabel('[1000 km]'); ylabel('[1000 km]');
subplot(2,2,4); dd = (L(:,1) - L(1,1))/c.DAY; semilogy(dd, L(:,8), dd, 3*L(:,9)); grid on
legend('true position error', '3 sigma from the filter'); title('Kalman filter: error against its own bound'); xlabel('days after reaching orbit'); ylabel('[km]');

%% ======================== FUNCTIONS (MATLAB wants them at the end of a script) ========================
function s = utc(t), s = datestr(datenum(2027, 1, 1) + t/86400, 'dd mmm yyyy HH:MM'); end
function u = unit(v), u = v/sqrt(sum(v.^2)); end
function M = R1(a), M = [1 0 0; 0 cos(a) sin(a); 0 -sin(a) cos(a)]; end
function M = R2(a), M = [cos(a) 0 -sin(a); 0 1 0; sin(a) 0 cos(a)]; end
function M = R3(a), M = [cos(a) sin(a) 0; -sin(a) cos(a) 0; 0 0 1]; end

function [m, vm, s] = eph(t, c)
% Cubic Hermite interpolation of the JPL table: Moon position, Moon velocity, Sun position.
H = 3600;  i = min(max(floor(t/H) + 1, 1), size(c.E, 1) - 1);  a = c.E(i,:)';  b = c.E(i+1,:)';
q = (t - a(1))/H;  q2 = q*q;  q3 = q2*q;
h1 = 2*q3 - 3*q2 + 1;  h2 = (q3 - 2*q2 + q)*H;  h3 = 3*q2 - 2*q3;  h4 = (q3 - q2)*H;
m = h1*a(2:4) + h2*a(5:7) + h3*b(2:4) + h4*b(5:7);
vm = (6*q2 - 6*q)/H*(a(2:4) - b(2:4)) + (3*q2 - 4*q + 1)*a(5:7) + (3*q2 - 2*q)*b(5:7);
s = h1*a(8:10) + h2*a(11:13) + h3*b(8:10) + h4*b(11:13);
end

function M = ecef2eci(t, c)
% Ground-fixed to inertial axes: spin (GAST) + precession + main nutation terms.
d = c.JD0 + t/86400 - 2451545;  T = d/36525;  A = pi/180/3600;
ze = (2306.2181*T + .30188*T^2)*A;  zz = (2306.2181*T + 1.09468*T^2)*A;  th = (2004.3109*T - .42665*T^2)*A;
Om = deg2rad(125.04452 - 1934.136261*T);  L = deg2rad(280.4665 + 36000.7698*T);  Lm = deg2rad(218.3165 + 481267.8813*T);
dpsi = (-17.20*sin(Om) - 1.32*sin(2*L) - .23*sin(2*Lm) + .21*sin(2*Om))*A;
deps = (9.20*cos(Om) + .57*cos(2*L) + .10*cos(2*Lm) - .09*cos(2*Om))*A;
ep = (84381.448 - 46.815*T)*A;
gast = deg2rad(mod(280.46061837 + 360.98564736629*d + .000387933*T^2, 360)) + dpsi*cos(ep);
PN = R1(-ep - deps)*R3(-dpsi)*R1(ep)*R3(-zz)*R2(th)*R3(-ze);
M = PN'*R3(-gast);
end

function r = geodetic(la, lo)
% Latitude, longitude [deg] on the WGS84 ellipsoid to ground-fixed x, y, z [km].
a = 6378.137;  e2 = 6.69437999014e-3;  N = a/sqrt(1 - e2*sind(la)^2);
r = [N*cosd(la)*cosd(lo); N*cosd(la)*sind(lo); N*(1 - e2)*sind(la)];
end

function [a, G, GM, srp] = accel(t, r, ks, emp, dm, c)
% FORCES: Earth + J2 + Moon + Sun + sunlight pressure + small unknown force.
% G = d(acc)/d(r), GM = d(acc)/d(Moon position): needed by the Kalman filter.
[m, ~, s] = eph(t, c);  m = m + dm;  R = norm(r);  dM = m - r;  dS = s - r;
Dm = norm(dM);  Ds = norm(dS);  M = norm(m);  SS = norm(s);
k = 1.5*c.J2*c.MUE*c.RE^2/R^5;  u2 = (r(3)/R)^2;  cc = [1;1;3];
srp = -c.SRP*dS/Ds^3;                                        % sunlight pushes away from the Sun
a = -c.MUE*r/R^3 - k*r.*(cc - 5*u2) ...                      % Earth and its bulge
    + c.MUM*(dM/Dm^3 - m/M^3) + c.MUS*(dS/Ds^3 - s/SS^3) ... % Moon and Sun pull the craft AND the Earth
    + ks*srp + emp;
if nargout > 1
    I = eye(3);
    G = 3*c.MUE*(r*r')/R^5 + 3*c.MUM*(dM*dM')/Dm^5 + 3*c.MUS*(dS*dS')/Ds^5 ...
        - (c.MUE/R^3 + c.MUM/Dm^3 + c.MUS/Ds^3)*I ...
        + k*(5*(r*r')/R^2.*((cc - 7*u2)*[1 1 1]) + 10*r(3)/R^2*r*[0 0 1] - diag(cc - 5*u2));
    GM = c.MUM*(3*(m*m')/M^5 - 3*(dM*dM')/Dm^5 + (1/Dm^3 - 1/M^3)*I);
end
end

function [y, P] = flow(t, y, t1, c, ks, emp, dm)
% PROPAGATION: Runge-Kutta 4 from t to t1, y = [r; v]. P = 6x13 sensitivity to [r0 v0 ks emp MoonPosition].
if nargin < 5, ks = 1; emp = [0;0;0]; dm = [0;0;0]; end
stm = nargout > 1;  P = [eye(6), zeros(6, 7)];
while t < t1 - 1e-6
    d = y(1:3) - eph(t, c);                                  % short steps near Earth and Moon, long in deep space
    h = min([600, .03*sqrt(norm(y(1:3))^3/c.MUE), .03*sqrt(norm(d)^3/c.MUM), t1 - t]);
    if stm
        [k1, p1] = deriv(t, y, P, ks, emp, dm, c);                   [k2, p2] = deriv(t + h/2, y + h/2*k1, P + h/2*p1, ks, emp, dm, c);
        [k3, p3] = deriv(t + h/2, y + h/2*k2, P + h/2*p2, ks, emp, dm, c);  [k4, p4] = deriv(t + h, y + h*k3, P + h*p3, ks, emp, dm, c);
        P = P + h/6*(p1 + 2*p2 + 2*p3 + p4);
    else
        k1 = [y(4:6); accel(t, y(1:3), ks, emp, dm, c)];              y2 = y + h/2*k1;
        k2 = [y2(4:6); accel(t + h/2, y2(1:3), ks, emp, dm, c)];      y3 = y + h/2*k2;
        k3 = [y3(4:6); accel(t + h/2, y3(1:3), ks, emp, dm, c)];      y4 = y + h*k3;
        k4 = [y4(4:6); accel(t + h, y4(1:3), ks, emp, dm, c)];
    end
    y = y + h/6*(k1 + 2*k2 + 2*k3 + k4);  t = t + h;
end
end
function [dy, dP] = deriv(t, y, P, ks, emp, dm, c)
[a, G, GM, srp] = accel(t, y(1:3), ks, emp, dm, c);  dy = [y(4:6); a];
dP = [P(4:6,:); G*P(1:3,:)];  dP(4:6, 7:13) = dP(4:6, 7:13) + [srp, eye(3), GM];
end

function [e, nu] = conic(R, tof, c)
% Ellipse from the parking orbit that reaches distance R after tof: eccentricity e, angle flown nu.
rp = c.RP;  lo = (R - rp)/(R + rp);  hi = .99999;  e = [];  nu = [];
if tof > ftime(lo, R, rp, c.MUE), return; end                % slower than the slowest possible path
for k = 1:45
    e = (lo + hi)/2;
    if ftime(e, R, rp, c.MUE) > tof, lo = e; else, hi = e; end
end
nu = acos(min(max((rp*(1 + e)/R - 1)/e, -1), 1));
end
function T = ftime(e, R, rp, mu)
a = rp/(1 - e);  E = acos(min(max((1 - R/a)/e, -1), 1));  T = sqrt(a^3/mu)*(E - e*sin(E));   % Kepler's equation
end

function [n, az] = plane(tl, rm, c)
% Orbit plane that holds the pad at lift-off and the Moon at arrival. Returns normal and launch azimuth.
rL = ecef2eci(tl, c)*c.PAD;  n = unit(cross(rL, rm));  if n(3) < 0, n = -n; end      % fly east
u = unit(rL);  east = unit(cross([0;0;1], u));  north = cross(u, east);  d = cross(n, u);
az = mod(rad2deg(atan2(c.VC*(d'*east) - c.WE*hypot(rL(1), rL(2)), c.VC*(d'*north))), 360);   % seen from the pad
end

function x = transfer(tl, tof, c)
% Fast two-body estimate of one launch: geometry and cost.
coast = 7200;  x = [];  up = unit(ecef2eci(tl, c)*c.PAD);
for k = 1:3                                                  % the coast depends on where the Moon will be
    ta = tl + c.ASC + coast + tof;  [rm, vm] = eph(ta, c);  [n, az] = plane(tl, rm, c);
    [e, nu] = conic(norm(rm), tof, c);  if isempty(e), return; end
    ar = unit(rm);  p0 = cos(nu)*ar - sin(nu)*cross(n, ar);  % direction of the departure burn
    u0 = cos(c.ANG)*up + sin(c.ANG)*cross(n, up);            % orbit insertion point
    coast = (mod(atan2(cross(u0, p0)'*n, u0'*p0), 2*pi) + 2*pi)/(c.VC/c.RP);   % one extra orbit to check the ship
end
vp = sqrt(c.MUE*(1 + e)/c.RP);
va = sqrt(c.MUE/(c.RP*(1 + e)))*e*sin(nu)*ar + c.RP*vp/norm(rm)*cross(n, ar);
x = struct('tl', tl, 'ta', ta, 'az', az, 'n', n, 'coast', coast, 'dv', vp - c.VC, ...
           'loi', sqrt(norm(va - vm)^2 + 2*c.MUM/c.RL) - c.VL, 'tof', tof);
end

function best = scan(days, c)
% Every launch time, every flight time: keep the cheapest one inside the azimuth limits, per day.
best = [];
for day = days
    b = [];
    for tl = day*86400 + (0:1200:85200)
        [~, az] = plane(tl, eph(tl + 4*86400, c), c);
        if az < c.AZ(1) - 12 || az > c.AZ(2) + 12, continue; end
        for tf = [3 3.5 4 4.5]*86400
            x = transfer(tl, tf, c);
            if ~isempty(x) && x.az >= c.AZ(1) && x.az <= c.AZ(2) && (isempty(b) || x.dv + x.loi < b.dv + b.loi), b = x; end
        end
    end
    best = [best, b];
end
end

function w = window(x, c)
% Open and close times: walk in 10 min, then 1 min steps until the azimuth limit.
w = [0 0];  sg = [-1 1];
for k = 1:2
    t = x.tl;
    for h = [600 60]
        while true
            y = transfer(t + sg(k)*h, x.tof, c);
            if isempty(y) || y.az < c.AZ(1) || y.az > c.AZ(2), break; end
            t = t + sg(k)*h;
        end
    end
    w(k) = t;
end
end

function [b, vi] = bplane(t, y, dm, c)
% Where the incoming hyperbola aims, relative to the Moon: [B.T; B.R; time to lowest point * v].
[m, vm] = eph(t, c);  r = y(1:3) - m - dm;  v = y(4:6) - vm;  R = norm(r);  h = cross(r, v);
vi = sqrt(v'*v - 2*c.MUM/R);  a = -c.MUM/vi^2;  ev = cross(v, h)/c.MUM - r/R;  e = norm(ev);  hh = unit(h);
S = ev/e^2 + sqrt(1 - 1/e^2)*cross(hh, ev/e);                % incoming direction
B = norm(h)/vi*cross(S, hh);  T = unit(cross(S, c.POLE));  Rr = cross(S, T);
sH = (r'*v)/(e*sqrt(-c.MUM*a));  ttp = -sqrt(-a^3/c.MUM)*(e*sH - asinh(sH));
b = [B'*T; B'*Rr; ttp*vi];
end
function f = bmiss(t, y, dm, ta, c)
% Distance from the goal: polar orbit, 100 km lowest point, on time.
[b, vi] = bplane(t, y, dm, c);  f = b - [0; sqrt(c.RL^2 + 2*c.MUM*c.RL/vi^2); (ta - t)*vi];
end

function p = solve3(F, p, dp, sc, tol)
% Newton's method with step control.
f = F(p);
for it = 1:40
    if norm(f) < tol, return; end
    J = zeros(3);  for j = 1:3, q = p; q(j) = q(j) + dp(j); J(:,j) = (F(q) - f)/dp(j); end
    s = -J\f;  s = s*min(1, 1/max(abs(s)./sc));  a = 1;  fn = F(p + s);
    while norm(fn) >= norm(f) && a > .02, a = a/2; fn = F(p + a*s); end
    p = p + a*s;  f = fn;
end
error('no convergence, miss %g km', norm(f));
end

function y = insertion(x, daz, c)
% State when the rocket reaches orbit. daz turns the launch azimuth a little.
u = unit(ecef2eci(x.tl, c)*c.PAD);  n = cos(daz)*x.n + sin(daz)*cross(u, x.n);
u0 = cos(c.ANG)*u + sin(c.ANG)*cross(n, u);  y = [c.RP*u0; c.VC*cross(n, u0)];
end
function y = afterburn(p, x, t0, c)
y = flow(t0, insertion(x, p(3), c), t0 + p(1), c);  y(4:6) = y(4:6) + p(2)*unit(y(4:6));
end
function f = centre(y, ta, c), f = y(1:3) - eph(ta, c); end

function D = design(x, c)
% Full-force targeting. Knobs: coast time, burn size, launch azimuth. Targets: 3 B-plane numbers.
t0 = x.tl + c.ASC;  ta = x.ta;  p = [x.coast; x.dv; 0];  dp = [.05 1e-6 1e-6];  sc = [120; .02; .03];  z = [0;0;0];
c0 = c;  c0.MUM = 1e-9;                                      % first hit the Moon's centre with its gravity off
p = solve3(@(p) centre(flow(t0 + p(1), afterburn(p, x, t0, c0), ta, c0), ta, c0), p, dp, sc, 300);
p = solve3(@(p) bmiss(ta - 43200, flow(t0 + p(1), afterburn(p, x, t0, c), ta - 43200, c), z, ta, c), p, dp, sc, 20);
p = solve3(@(p) bmiss(ta, flow(t0 + p(1), afterburn(p, x, t0, c), ta, c), z, ta, c), p, dp, sc, .01);
D.p = p;  D.t0 = t0;  D.ta = ta;  D.t_tli = t0 + p(1);  D.y0 = insertion(x, p(3), c);  D.ytli = afterburn(p, x, t0, c);
D.park = flow(t0, D.y0, D.t_tli, c);  D.yend = flow(D.t_tli, D.ytli, ta, c);
q = [.1 .5 2 3 (ta - D.t_tli)/86400 - .5]*86400;  D.way = zeros(4, 5);      % way points on the planned path
for k = 1:5, y = flow(D.t_tli, D.ytli, D.t_tli + q(k), c); D.way(:,k) = [D.t_tli + q(k); y(1:3)]; end
end

function [s, vs] = station(t, pos, dt, c)
s = ecef2eci(t, c)*R3(-c.WE*dt)*pos;  vs = cross([0;0;c.WE], s);
end
function se = visible(t, r, s, c)
% sin(elevation) if the station sees the craft (10 deg above horizon, not behind the Moon), else 0.
d = r - s;  rho = norm(d);  e = d/rho;  se = e'*unit(s);  m = eph(t, c) - s;  a = m'*e;
if se < sind(10) || (a < rho && norm(m - a*e) < c.RM), se = 0; end
end
function [h, H] = radio(y, s, vs, k)
% Range and range-rate, and how they change with the 16 filter states.
d = y(1:3) - s;  w = y(4:6) - vs;  rho = norm(d);  e = d/rho;  rr = e'*w;  h = [rho; rr];
H = zeros(2, 16);  H(1,1:3) = e';  H(1,13+k) = 1;  H(2,1:3) = (w - rr*e)'/rho;  H(2,4:6) = e';
end

function [x, P] = ekf_predict(t, x, P, t1, c)
% KALMAN PREDICT. x = [pos 3, vel 3, sunlight factor, small force 3, Moon position error 3, station biases 3].
[y, F] = flow(t, x(1:6), t1, c, x(7), x(8:10), x(11:13));  dt = t1 - t;  b = exp(-dt/c.TAU);  I = eye(3);
Phi = eye(16);  Phi(1:6, 1:13) = F;  Phi(8:10, 8:10) = b*I;                 % small force slowly forgets itself
Q = zeros(16);  Q(8:10, 8:10) = c.S.emp^2*(1 - b^2)*I;
Q(1:6, 1:6) = 1e-21*[dt^3/3*I, dt^2/2*I; dt^2/2*I, dt*I];
x(1:6) = y;  x(8:10) = b*x(8:10);  P = Phi*P*Phi' + Q;                      % stretch uncertainty, add doubt
end
function [xi, P] = ekf_correct(x, P, z, hf, R)
% KALMAN CORRECT, iterated, Joseph form.
xi = x;
for it = 1:4
    [h, H] = hf(xi);  K = (P*H')/(H*P*H' + R);                              % gain: trust data or model?
    new = x + K*(z - h - H*(x - xi));  d = norm(new(1:3) - xi(1:3));  xi = new;
    if d < 1e-6, break; end
end
A = eye(16) - K*H;  P = A*P*A' + K*R*K';
end
function [h, H] = gpsmodel(x), h = x(1:6); H = [eye(6), zeros(6, 10)]; end
function [h, H] = dsnmodel(x, s, vs, k), [h, H] = radio(x(1:6), s, vs, k); h(1) = h(1) + x(13+k); end

function dv = retarget(t, x, D, dv0, keep, c)
% GUIDANCE: burn NOW so that the ESTIMATED path meets the goal at the Moon. dv0 = first guess.
% keep = 2 for the departure burn: it happens almost opposite the Moon, where a sideways push has nearly no
% effect on the arrival point. We drop that weak direction (SVD) and leave it to the first correction.
v = x(4:6) + dv0;  ta = D.ta;
if ta - t > 3*86400
    for k = 1:size(D.way, 2)                                                % first rejoin the planned path
        if D.way(1,k) > t + 3600, v = gnewton(t, x, v, D.way(1,k), 1, D.way(2:4,k), ta, keep, c); end
    end
    v = gnewton(t, x, v, ta - 43200, 20, [], ta, keep, c);
end
dv = gnewton(t, x, v, ta, 1e-2, [], ta, keep, c) - x(4:6);
end
function v = gnewton(t, x, v, t1, tol, way, ta, keep, c)
old = inf;  s = [0;0;0];
for it = 1:60
    [y, F] = flow(t, [x(1:3); v], t1, c, x(7), x(8:10), x(11:13));
    if ~isempty(way), f = y(1:3) - way;  J = eye(3, 6);
    else
        f = bmiss(t1, y, x(11:13), ta, c);  J = zeros(3, 6);  dq = [1e-2 1e-2 1e-2 1e-6 1e-6 1e-6];
        for j = 1:6, q = y; q(j) = q(j) + dq(j); J(:,j) = (bmiss(t1, q, x(11:13), ta, c) - f)/dq(j); end
    end
    [U, W, V] = svd(J*F(:,4:6));  w = diag(W);  g = U(:,1:keep)'*f;  e = norm(g);
    if e < tol, return; end
    if e > old && norm(s) > 1e-9, s = s/2; v = v - s; continue; end         % overshoot: go half way back
    old = e;  s = -V(:,1:keep)*(g./w(1:keep));  s = s*min(1, .03/norm(s));  v = v + s;
end
error('guidance did not converge');
end
function tb = ignition(t, x, D, c)
% Move the departure burn in TIME so that it starts over the planned point of the orbit.
p = D.park(1:3);  n = unit(cross(p, D.park(4:6)));  tb = D.t_tli;
for k = 1:5
    q = flow(t, x(1:6), tb, c, x(7), x(8:10), x(11:13));  q = q(1:3);
    tb = tb + atan2(cross(q, p)'*n, q'*p)/(c.VC/c.RP);
end
end
function dv = capture(t, y, dm, c)
% Burn that turns the fly-by into a circular lunar orbit.
[m, vm] = eph(t, c);  r = y(1:3) - m - dm;  v = y(4:6) - vm;  hz = v - (v'*r)/(r'*r)*r;
dv = sqrt(c.MUM/norm(r))*unit(hz) - v;
end
function o = lunar_orbit(t, y, dm, c)
% Lowest height, highest height, inclination.
[m, vm] = eph(t, c);  r = y(1:3) - m - dm;  v = y(4:6) - vm;  R = norm(r);  h = cross(r, v);
a = 1/(2/R - v'*v/c.MUM);  e = norm(cross(v, h)/c.MUM - r/R);
o = [a*(1 - e) - c.RM, a*(1 + e) - c.RM, acosd(unit(h)'*c.POLE)];
end

function out = fly(D, E, steer, say, c)
% ONE MISSION. E = error sizes of the real world. The filter always assumes the full list c.S.
S = c.S;  ks = 1 + E.srp*randn;  emp = E.emp*randn(3,1);  bias = E.bias*randn(3,1);      % the real world is a
ct = c;  ct.MUM = c.MUM*(1 + E.gm*randn);  dm = E.moon*randn(3,1);                       % little different from
sta = c.DSN + E.sta*randn(3,3);  ut = E.ut1*randn;  air = E.tropo*randn(3,1);            % the plan
t = D.t0;  ta = D.ta;  yt = D.y0 + [E.ins(1)*randn(3,1); E.ins(2)*randn(3,1)];
x = [D.y0; 1; zeros(9,1)];  o3 = ones(1,3);
P = diag([2*o3, 2e-3*o3, S.srp, S.emp*o3, S.moon*o3, S.bias*o3].^2);
R = diag([S.rng^2 + (3*S.tropo)^2 + S.sta^2, S.dop^2 + (2e-8)^2]);  Rg = diag([S.gps(1)^2*o3, S.gps(2)^2*o3]);
nm = {'AIM','TLI','TCM-1','TCM-2','TCM-3','TCM-4','LOI'};
te = [D.t_tli - 1200, 0, D.t_tli + [.4 1.5]*86400, ta - [1 .25]*86400, ta];
out.tcm = 0;  L = zeros(3000, 9);  nees = zeros(3000, 1);  n = 0;
for i = 1:numel(nm)
    while t < te(i) - 1e-6
        rr = norm(x(1:3));  st = 600;  if rr < c.RE + 3000, st = 60; elseif rr < 6e4, st = 300; end
        t1 = min(t + st, te(i));
        yt = flow(t, yt, t1, ct, ks, emp, dm);                                           % TRUTH moves
        b = exp(-(t1 - t)/c.TAU);  emp = b*emp + E.emp*sqrt(1 - b^2)*randn(3,1);
        [x, P] = ekf_predict(t, x, P, t1, c);  t = t1;                                   % FILTER predicts
        if norm(yt(1:3)) < c.RE + 3000                                                   % GPS near Earth
            z = yt + [E.gps(1)*randn(3,1); E.gps(2)*randn(3,1)];
            [x, P] = ekf_correct(x, P, z, @gpsmodel, Rg);
        else                                                                             % deep space: best DSN station
            se = zeros(1,3);  for k = 1:3, se(k) = visible(t, yt(1:3), station(t, c.DSN(:,k), 0, c), c); end
            [sb, k] = max(se);
            if sb > 0
                [s, vs] = station(t, sta(:,k), ut, c);  z = radio(yt, s, vs, k);         % real station
                z = z + [bias(k) + E.rng*randn + air(k)/sb; E.dop*randn];
                [s, vs] = station(t, c.DSN(:,k), 0, c);                                  % where we THINK it is
                [x, P] = ekf_correct(x, P, z, @(x) dsnmodel(x, s, vs, k), R);
            end
        end
        er = x(1:6) - yt;  n = n + 1;  nees(n) = er'*(P(1:6,1:6)\er);
        L(n,:) = [t, yt', norm(er(1:3)), sqrt(trace(P(1:3,1:3)))];
    end
    kind = 'tcm';  name = nm{i};
    if strcmp(name, 'AIM'), te(2) = ignition(t, x, D, c); continue; end
    if strcmp(name, 'TLI'), kind = 'tli';  dv = retarget(t, x, D, D.p(2)*unit(x(4:6)), 2, c);
    elseif strcmp(name, 'LOI'), kind = 'loi';  out.before = lunar_orbit(t, yt, dm, ct);  out.poserr = norm(er(1:3));
        dv = capture(t, x(1:6), x(11:13), c);
    elseif steer, dv = retarget(t, x, D, [0;0;0], 3, c);
    else, continue;
    end
    m = max(norm(dv), 1e-12);  u = dv/m;  if strcmp(kind, 'tcm'), out.tcm = out.tcm + m*1e3; end
    if say, fprintf('  %s UTC  %-6s %9.3f m/s | position error %8.3f km, velocity error %8.4f m/s\n', utc(t), name, m*1e3, norm(er(1:3)), norm(er(4:6))*1e3); end
    e = E.(kind);  w = m*e(2)*randn(3,1);                                                % truth gets the imperfect burn
    yt(4:6) = yt(4:6) + dv*(1 + e(1)*randn) + (w - (w'*u)*u) + E.flr*randn(3,1);
    x(4:6) = x(4:6) + dv;  e = S.(kind);  uu = u*u';                                     % filter knows only the command
    P(4:6,4:6) = P(4:6,4:6) + (m*e(1))^2*uu + (m*e(2))^2*(eye(3) - uu) + S.flr^2*eye(3); % and admits the doubt
    n = n + 1;  L(n,:) = [t + 1e-3, yt', L(n-1,8:9)];  nees(n) = nees(n-1);  out.dvs(i) = m*1e3;            % state just AFTER the burn
end
out.orbit = lunar_orbit(t, yt, dm, ct);  out.log = L(1:n,:);  out.nees = mean(nees(1:n));  out.te = te;  out.ct = ct;  out.dm = dm;  out.ks = ks;
end
