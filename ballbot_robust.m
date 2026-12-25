%% Ballbot robustness test: sensor noise + delay  (PID / LQR / MPC, tuned gains)
% Test A: no pushes, 5 deg start. Success = did not fall AND |tilt| < 2 deg during the last 5 s.
%         Grid: delay [0 20 40 60 80 ms] x noise [0 1 3] x 5 random seeds.
% Test B: largest first push (N*s) survived, no noise, for delays 0..30 ms.
% Needs only Control System Toolbox (lqr). No quadprog / ode45 (fixed-step RK4, built-in QP solver).
clear; clc; close all;

%% ---------------- Parameters (same as ballbot_matlab.m) ----------------
p.mi = 2.29;  p.ri = 0.125;  p.Thi = (2/3)*p.mi*p.ri^2;
p.mb = 11;    p.l = 0.30;    p.Thb = 0.60;   p.g = 9.81;
p.Bpsi = 0.01; p.Bm = 0.01;  p.tauMax = 6;
Ts = 0.01;  Tend = 10;  X0 = [0; deg2rad(5); 0; 0];
SIG = [0.002; 0.0035; 0.05; 0.05];       % base noise std: psi, phi [rad], psi_dot, phi_dot [rad/s]
NOPUSH = @(t) 0;

%% ---------------- Linearization and tuned gains ----------------
n = 4; e_ = 1e-6; A = zeros(n);
for i = 1:n
    dx = zeros(n,1); dx(i) = e_;
    A(:,i) = (dyn(dx,0,0,p) - dyn(-dx,0,0,p)) / (2*e_);
end
B = (dyn(zeros(n,1), e_,0,p) - dyn(zeros(n,1),-e_,0,p)) / (2*e_);
R = 1;
K_base = lqr(A,B,diag([1 100 1 10]),R);
K_lqr  = lqr(A,B,diag([1 3000 1 10]),R);
K_pid  = K_base .* [1 1.6 1 1];

%% ---------------- MPC setup (condensed, horizon 0.6 s) ----------------
N = 60;
Mexp = expm([A B; zeros(1,n+1)]*Ts);  Ad = Mexp(1:n,1:n);  Bd = Mexp(1:n,n+1);
Qd = diag([1 3000 1 10])*Ts;  Rd = R*Ts;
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
H  = 2*(Gam'*Qb*Gam + Rd*eye(N));  H = (H+H')/2;
mpc = struct('H',H,'Fm',2*Gam'*Qb*Phi,'lb',-p.tauMax*ones(N,1),'ub',p.tauMax*ones(N,1));

names = {'PID','LQR','MPC'};
ctrls = {@(x,t) -K_pid*x, @(x,t) -K_lqr*x, @(x,t) mpc_ctrl(x,mpc,t)};

%% ---------------- Test A: noise + delay ----------------
delays = [0 2 4 6 8];  nscales = [0 1 3];  seeds = 1:5;     % delay in samples (x10 ms)
surv = zeros(3, numel(delays), numel(nscales));
rmsT = nan(3, numel(delays), numel(nscales));
for c = 1:3
    for a = 1:numel(delays)
        for b_ = 1:numel(nscales)
            sd = seeds; if nscales(b_) == 0, sd = 1; end
            okv = false(1,numel(sd));  rv = nan(1,numel(sd));
            for s = 1:numel(sd)
                [ok,t,ph,u] = simNoisy(ctrls{c}, p, Ts, Tend, X0, delays(a), nscales(b_), sd(s), NOPUSH, SIG);
                okv(s) = ok && max(abs(ph(t>5))) < deg2rad(2);
                if okv(s), m_ = (t>1 & t<3); rv(s) = sqrt(mean(u(m_).^2)); end
            end
            surv(c,a,b_) = 100*mean(okv);
            if any(okv), rmsT(c,a,b_) = mean(rv(okv)); end
            fprintf('%s  delay=%2d ms  noise x%d : survive %3.0f%%   RMS torque(1-3 s)=%.2f\n', ...
                    names{c}, delays(a)*10, nscales(b_), surv(c,a,b_), rmsT(c,a,b_));
        end
    end
end

%% ---------------- Test B: largest survivable push vs delay ----------------
dB = [0 1 2 3];  maxP = zeros(3, numel(dB));
for c = 1:3
    for a = 1:numel(dB)
        best = 0;
        for F = 30:10:160                                  % force over 0.1 s -> impulse = F/10 N*s
            pf = @(t) F*(t >= 3.5 && t < 3.6);
            ok = simNoisy(ctrls{c}, p, Ts, Tend, X0, dB(a), 0, 1, pf, SIG);
            if ok, best = F; else, break; end
        end
        maxP(c,a) = best/10;
        fprintf('%s  delay=%2d ms : max push survived = %.1f N*s\n', names{c}, dB(a)*10, maxP(c,a));
    end
end

%% ---------------- Plots ----------------
figure('Name','Ballbot robustness','Position',[100 100 1100 380]);
for b_ = [1 3]
    subplot(1,3, 1 + (b_==3)); hold on; grid on;
    for c = 1:3, plot(delays*10, surv(c,:,b_), '-o', 'LineWidth',1.5); end
    xlabel('measurement delay [ms]'); ylabel('balanced [%]'); ylim([-5 105]);
    title(sprintf('noise x%d', nscales(b_))); if b_ == 1, legend(names); end
end
subplot(1,3,3); hold on; grid on;
for c = 1:3, plot(dB*10, maxP(c,:), '-o', 'LineWidth',1.5); end
xlabel('measurement delay [ms]'); ylabel('max push survived [N s]'); title('push-size margin');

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

function [ok,t,ph,u] = simNoisy(ctrl, p, Ts, Tend, X0, delay, nscale, seed, pushFun, SIG)
rng(seed);
steps = round(Tend/Ts);  x = X0;  buf = repmat(x,1,delay+1);   % measurement delay buffer
t = zeros(1,steps); ph = zeros(1,steps); u = zeros(1,steps); ok = true;
for k = 1:steps
    tk   = (k-1)*Ts;
    meas = buf(:,1) + nscale*SIG.*randn(4,1);
    tau  = max(-p.tauMax, min(p.tauMax, ctrl(meas,tk)));
    d    = pushFun(tk);
    x    = rk4step(rk4step(x,tau,d,Ts/2,p),tau,d,Ts/2,p);
    buf  = [buf(:,2:end), x];
    t(k) = tk;  ph(k) = x(2);  u(k) = tau;
    if abs(x(2)) > deg2rad(60)
        ok = false;  t = t(1:k);  ph = ph(1:k);  u = u(1:k);  return
    end
end
end

function u = mpc_ctrl(x, mpc, tk)
% projected Newton for  min 0.5 z'Hz + f'z,  lb <= z <= ub
persistent z
H = mpc.H;  lb = mpc.lb;  ub = mpc.ub;  f = mpc.Fm*x;
if tk == 0 || isempty(z), z = zeros(size(f)); end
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
u = z(1);
z = [z(2:end); z(end)];
end
