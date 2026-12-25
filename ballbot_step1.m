%% Ballbot step 1: reference tracking (1 m) with a tilt limit + parameter-uncertainty Monte Carlo
% Controllers (all tuned for the same task, same gain cap |K_tilt| <= 100):
%   PID   : cascade  (outer ball-position loop -> tilt reference, inner tilt PD)
%   LQR   : state feedback on the error  X - Xref
%   MPC   : 0.6 s horizon, torque limit as hard box constraint, tilt limit (10 deg) as soft penalty
% Task: start upright, reference steps to x = 1 m at t = 0.5 s, torque |tau| <= 6 N*m, tilt should stay <= ~10 deg.
% Needs only Control System Toolbox (lqr). No quadprog / ode45.
clear; clc; close all;

%% ---------------- Parameters ----------------
p.mi = 2.29;  p.ri = 0.125;  p.Thi = (2/3)*p.mi*p.ri^2;
p.mb = 11;    p.l = 0.30;    p.Thb = 0.60;   p.g = 9.81;
p.Bpsi = 0.01; p.Bm = 0.01;  p.tauMax = 6;
Ts = 0.01;  Tend = 8;  XREF = 1.0;  TSTEP = 0.5;  PHIMAX = deg2rad(10);
xref = @(t) XREF*(t >= TSTEP);
Xr   = @(t) [xref(t)/p.ri; 0; 0; 0];

%% ---------------- Linearization ----------------
n = 4; e_ = 1e-6; A = zeros(n);
for i = 1:n
    dx = zeros(n,1); dx(i) = e_;
    A(:,i) = (dyn(dx,0,0,p) - dyn(-dx,0,0,p)) / (2*e_);
end
B = (dyn(zeros(n,1), e_,0,p) - dyn(zeros(n,1),-e_,0,p)) / (2*e_);

%% ---------------- Controllers ----------------
% cascade PID (tuned): inner tilt PD (kp, kd), outer ball loop (kop, kod), tilt reference clipped
kp = 90; kd = 12.4; kop = 0.2; kod = 0.3;
ctrlPID = @(X,t) kp*(X(2) - min(max(kop*(xref(t) - p.ri*X(1)) - kod*p.ri*X(3), -PHIMAX), PHIMAX)) + kd*X(4);

% LQR (tuned)
K_lqr   = lqr(A,B,diag([3 3000 1 10]),1);
ctrlLQR = @(X,t) -K_lqr*(X - Xr(t));
fprintf('LQR K = '); disp(K_lqr);

% MPC (tuned weights, horizon N = 60 -> 0.6 s)
N = 60;  R = 1;
Mexp = expm([A B; zeros(1,n+1)]*Ts);  Ad = Mexp(1:n,1:n);  Bd = Mexp(1:n,n+1);
Qd = diag([10 1000 1 10])*Ts;  Rd = R*Ts;
Pt = Qd;
for it = 1:20000
    Pn = Qd + Ad'*Pt*Ad - Ad'*Pt*Bd*((Rd + Bd'*Pt*Bd)\(Bd'*Pt*Ad));  Pn = (Pn+Pn')/2;
    if norm(Pn-Pt,'fro') < 1e-10*norm(Pn,'fro'), Pt = Pn; break; end
    Pt = Pn;
end
Phi = zeros(n*N,n);  Gam = zeros(n*N,N);
for i = 1:N
    r_ = (i-1)*n+1 : i*n;  Phi(r_,:) = Ad^i;
    for j = 1:i, Gam(r_,j) = Ad^(i-j)*Bd; end
end
Qb = blkdiag(kron(eye(N-1),Qd), Pt);
H0 = 2*(Gam'*Qb*Gam + Rd*eye(N));  H0 = (H0+H0')/2;
mpc = struct('N',N,'H',H0,'Fm',2*Gam'*Qb*Phi,'lb',-p.tauMax*ones(N,1),'ub',p.tauMax*ones(N,1), ...
             'Pph',Phi(2:4:end,:),'Gph',Gam(2:4:end,:),'phimax',PHIMAX,'rho',1e4);
ctrlMPC = @(X,t) mpc_soft(X - Xr(t), mpc, t);

names = {'PID (cascade)','LQR','MPC'};  ctrls = {ctrlPID, ctrlLQR, ctrlMPC};

%% ---------------- Nominal tracking test ----------------
res = cell(1,3);
for c = 1:3
    [t,X,U,fell] = simTrack(ctrls{c}, p, Ts, Tend);
    res{c} = struct('t',t,'X',X,'U',U);
    m = trackMetrics(t, X, fell, p.ri, XREF, TSTEP);
    fprintf('%-14s: t90=%.2fs  overshoot=%.1f%%  settle(5 cm)=%.2fs  peak tilt=%.1f deg\n', ...
            names{c}, m.t90, m.os, m.settle, m.pk);
end

%% ---------------- Monte Carlo: +-20% on mi, mb, l, Thb (controllers use nominal model) ----------------
nMC = 30;  spread = 0.20;
S = nan(3,nMC);  PK = nan(3,nMC);  OKc = false(3,nMC);
for c = 1:3
    rng(0);
    for s = 1:nMC
        q = p;
        f = @() 1 + spread*(2*rand - 1);
        q.mi = p.mi*f();  q.Thi = (2/3)*q.mi*q.ri^2;
        q.mb = p.mb*f();  q.l = p.l*f();  q.Thb = p.Thb*f();
        [t,X,~,fell] = simTrack(ctrls{c}, q, Ts, Tend);
        m = trackMetrics(t, X, fell, p.ri, XREF, TSTEP);
        OKc(c,s) = ~fell && isfinite(m.settle);
        if OKc(c,s), S(c,s) = m.settle; end
        if ~fell, PK(c,s) = m.pk; end
    end
    fprintf('MC %-14s: success %3.0f%% | settle mean %.2f s (std %.2f) | peak tilt mean %.1f deg (max %.1f)\n', ...
        names{c}, 100*mean(OKc(c,:)), mean(S(c,:),'omitnan'), std(S(c,:),'omitnan'), ...
        mean(PK(c,:),'omitnan'), max(PK(c,:)));
end

%% ---------------- Plots ----------------
figure('Name','Ballbot tracking','Position',[100 100 950 750]);
subplot(3,1,1); hold on; grid on;
for c = 1:3, plot(res{c}.t, p.ri*res{c}.X(1,:), 'LineWidth',1.4); end
plot(res{1}.t, arrayfun(xref,res{1}.t), 'k--'); ylabel('ball position x [m]'); legend([names {'reference'}],'Location','southeast');
subplot(3,1,2); hold on; grid on;
for c = 1:3, plot(res{c}.t, rad2deg(res{c}.X(2,:)), 'LineWidth',1.4); end
yline(10,'k:'); yline(-10,'k:'); ylabel('tilt [deg]');
subplot(3,1,3); hold on; grid on;
for c = 1:3, plot(res{c}.t, res{c}.U, 'LineWidth',1.4); end
ylabel('torque [N m]'); xlabel('time [s]');

figure('Name','Monte Carlo settle time','Position',[150 150 500 380]);
mu = mean(S,2,'omitnan'); sg = std(S,0,2,'omitnan');
bar(mu); hold on; errorbar(1:3, mu(:)', sg(:)', 'k.', 'LineWidth',1.4);
set(gca,'XTickLabel',names); ylabel('settling time to 5 cm [s]'); grid on;
title(sprintf('+-%d%% parameter uncertainty, %d runs', 100*spread, nMC));

%% =================== Local functions ===================
function dX = dyn(X, tau, d, p)
phi = X(2); dpsi = X(3); dphi = X(4);
M = [p.Thi + (p.mi+p.mb)*p.ri^2,  p.mb*p.l*p.ri*cos(phi);
     p.mb*p.l*p.ri*cos(phi),      p.Thb + p.mb*p.l^2];
h = [-p.mb*p.l*p.ri*sin(phi)*dphi^2; -p.mb*p.g*p.l*sin(phi)];
Qg = [ tau - p.Bpsi*dpsi - p.Bm*(dpsi-dphi);  -tau + p.Bm*(dpsi-dphi)] + [0; d*p.l*cos(phi)];
qdd = M \ (Qg - h);
dX = [dpsi; dphi; qdd(1); qdd(2)];
end

function X = rk4step(X, tau, d, h, p)
k1 = dyn(X,tau,d,p);          k2 = dyn(X+h/2*k1,tau,d,p);
k3 = dyn(X+h/2*k2,tau,d,p);   k4 = dyn(X+h*k3,tau,d,p);
X  = X + h/6*(k1 + 2*k2 + 2*k3 + k4);
end

function [t,X,U,fell] = simTrack(ctrl, p, Ts, Tend)
steps = round(Tend/Ts);  x = zeros(4,1);  fell = false;
t = zeros(1,steps); X = zeros(4,steps); U = zeros(1,steps);
for k = 1:steps
    tk  = (k-1)*Ts;
    tau = max(-p.tauMax, min(p.tauMax, ctrl(x,tk)));
    x   = rk4step(rk4step(x,tau,0,Ts/2,p),tau,0,Ts/2,p);
    t(k) = tk;  X(:,k) = x;  U(k) = tau;
    if abs(x(2)) > deg2rad(60)
        fell = true;  t = t(1:k);  X = X(:,1:k);  U = U(1:k);  return
    end
end
end

function m = trackMetrics(t, X, fell, r, XREF, TSTEP)
if fell, m = struct('t90',Inf,'os',NaN,'settle',Inf,'pk',NaN); return; end
x  = r*X(1,:);
i9 = find(x >= 0.9*XREF & t >= TSTEP, 1);
m.t90 = Inf;  if ~isempty(i9), m.t90 = t(i9) - TSTEP; end
m.os  = max(0, (max(x) - XREF)/XREF*100);
idx = find(abs(x - XREF) > 0.05, 1, 'last');
if ~isempty(idx) && t(idx) < t(end) - 0.05, m.settle = t(idx) - TSTEP; else, m.settle = Inf; end
m.pk  = rad2deg(max(abs(X(2,:))));
end

function z = boxqp(H, f, z, lb, ub)
% projected Newton for  min 0.5 z'Hz + f'z,  lb <= z <= ub
z = min(max(z, lb), ub);
for it = 1:30
    g   = H*z + f;
    act = (z <= lb+1e-9 & g > 0) | (z >= ub-1e-9 & g < 0);
    fr  = ~act;
    if norm(g(fr)) < 1e-6, break; end
    dz = zeros(size(z));  dz(fr) = -H(fr,fr) \ g(fr);
    al = 1;  c0 = 0.5*z'*H*z + f'*z;
    for ls = 1:25
        zn = min(max(z + al*dz, lb), ub);
        if 0.5*zn'*H*zn + f'*zn <= c0 + 1e-4*(g'*(zn - z)), break; end
        al = al/2;
    end
    z = zn;
end
end

function u = mpc_soft(x, mpc, tk)
% torque limit = hard box constraint; tilt limit = quadratic penalty on predicted violations
persistent z
if tk == 0 || isempty(z), z = zeros(mpc.N,1); end
f0 = mpc.Fm*x;
z  = boxqp(mpc.H, f0, z, mpc.lb, mpc.ub);
for rd = 1:3
    ph   = mpc.Pph*x + mpc.Gph*z;                 % predicted tilt over the horizon
    viol = abs(ph) > mpc.phimax;
    if ~any(viol), break; end
    W   = diag(double(viol));
    tgt = sign(ph)*mpc.phimax;
    H   = mpc.H + 2*mpc.rho*(mpc.Gph'*W*mpc.Gph);  H = (H+H')/2;
    f   = f0 + 2*mpc.rho*(mpc.Gph'*W*(mpc.Pph*x - tgt));
    z   = boxqp(H, f, z, mpc.lb, mpc.ub);
end
u = z(1);
z = [z(2:end); z(end)];
end
