%% Ballbot (ball-balancing robot) - planar model: No control / PID / LQR / MPC
% One 2D plane (x-z). The 3D robot = two identical planes.
% State X = [psi; phi; psi_dot; phi_dot]
%   psi = ball rolling angle (x = r*psi), phi = body tilt from vertical
% Input tau = omniwheel torque, |tau| <= 6 N*m
% Needs: Control System Toolbox (lqr only). quadprog is optional (USE_QUADPROG flag).
% Run the whole file (R2016b or newer, local functions at the end).
clear; clc; close all;

%% ---------------- Parameters (Rezero-like) ----------------
p.mi = 2.29;  p.ri = 0.125;                % ball mass, radius
p.Thi = (2/3)*p.mi*p.ri^2;                 % hollow-ball inertia
p.mb = 11;    p.l = 0.30;  p.Thb = 0.60;   % body mass, COM height, body inertia
p.g = 9.81;
p.Bpsi = 0.01; p.Bm = 0.01;                % friction (assumed, tune these)
p.tauMax = 6;

Ts   = 0.01;      % controller / sample time [s]
Tend = 10;        % simulation length [s]
X0   = [0; deg2rad(5); 0; 0];    % start tilted 5 deg

%% ---------------- Linearization at X = 0 ----------------
n = 4; eps_ = 1e-6; A = zeros(n);
for i = 1:n
    dx = zeros(n,1); dx(i) = eps_;
    A(:,i) = (dyn(dx,0,0,p) - dyn(-dx,0,0,p)) / (2*eps_);
end
B = (dyn(zeros(n,1), eps_,0,p) - dyn(zeros(n,1),-eps_,0,p)) / (2*eps_);
disp('A ='); disp(A); disp('B^T ='); disp(B');
fprintf('Open-loop poles: '); disp(eig(A).');

%% ---------------- LQR ----------------
Q = diag([1 100 1 10]);  R = 1;
K_base = lqr(A,B,Q,R);                      % base gains (PID below is scaled from these)
Q_lqr  = diag([1 3000 1 10]);               % tuned (grid search, |K_tilt| <= 100)
K_lqr  = lqr(A,B,Q_lqr,R);
fprintf('LQR K = '); disp(K_lqr);

%% ---------------- PID-style state feedback (hand-scaled LQR gains) ----------------
% tau = -K*X  ->  Kp*phi + Kd*phi_dot + K_psi*psi + K_dpsi*psi_dot
% Replace with your own grid-tuned / true PID later.
K_pid = K_base .* [1 1.6 1 1];              % tuned (grid search, |K_tilt| <= 100)

%% ---------------- MPC (condensed QP, quadprog) ----------------
N  = 60;                                   % horizon = N*Ts = 0.6 s
% ZOH discretization with expm (no c2d, which needs a MEX file blocked on some PCs)
Mexp = expm([A B; zeros(1,n+1)]*Ts);
Ad = Mexp(1:n,1:n);  Bd = Mexp(1:n,n+1);
Q_mpc = diag([1 3000 1 10]);               % tuned (grid search)
Qd = Q_mpc*Ts;  Rd = R*Ts;                 % consistent with the continuous cost
% terminal cost: discrete Riccati iteration (no dare, avoids toolbox MEX files)
Pt = Qd;
for it = 1:20000
    Pn = Qd + Ad'*Pt*Ad - Ad'*Pt*Bd*((Rd + Bd'*Pt*Bd)\(Bd'*Pt*Ad));
    Pn = (Pn+Pn')/2;
    if norm(Pn-Pt,'fro') < 1e-10*norm(Pn,'fro'), Pt = Pn; break; end
    Pt = Pn;
end
Phi = zeros(n*N,n);  Gam = zeros(n*N,N);
for i = 1:N
    ri_ = (i-1)*n+1 : i*n;
    Phi(ri_,:) = Ad^i;
    for j = 1:i
        Gam(ri_,j) = Ad^(i-j)*Bd;
    end
end
Qb = blkdiag(kron(eye(N-1),Qd), Pt);
Rb = Rd*eye(N);
H  = 2*(Gam'*Qb*Gam + Rb);  H = (H+H')/2;
Fm = 2*Gam'*Qb*Phi;                        % f = Fm*x0
lb = -p.tauMax*ones(N,1);  ub = p.tauMax*ones(N,1);
% MPC solver choice. Default = built-in solver (no Optimization Toolbox needed).
% Set USE_QUADPROG = true only if quadprog works on your PC.
USE_QUADPROG = false;
useQP = USE_QUADPROG;
qpopt = [];
if useQP
    qpopt = optimoptions('quadprog','Display','off','Algorithm','interior-point-convex');
end
mpc = struct('H',H,'Fm',Fm,'lb',lb,'ub',ub,'opt',qpopt,'useQP',useQP,'L',max(eig(H)));

%% ---------------- Controllers ----------------
ctrls.none = @(x,t) 0;
ctrls.pid  = @(x,t) -K_pid*x;
ctrls.lqr  = @(x,t) -K_lqr*x;
ctrls.mpc  = @(x,t) mpc_ctrl(x,mpc);

names  = {'none','pid','lqr','mpc'};
labels = {'No control','PID','LQR','MPC'};
res = cell(1,4);
for k = 1:4
    fprintf('Simulating %s ...\n', labels{k});
    [t,X,U] = simulate(ctrls.(names{k}), p, Ts, Tend, X0);
    res{k} = struct('t',t,'X',X,'U',U);
    fell = abs(X(2,end)) > deg2rad(60);
    if fell
        fprintf('  %s: FELL at %.2f s\n', labels{k}, t(end));
    else
        % fair metrics (same thresholds for every controller)
        thr = deg2rad(1);
        lastExceed = @(lo,hi) max([0, t(abs(X(2,:)) > thr & t >= lo & t < hi) - lo]);
        ts0 = lastExceed(0, 3.5);              % initial settling after the 5 deg start
        tr1 = lastExceed(3.6, 7.0) + 0.1;      % recovery after push 1 (9 N*s)
        tr2 = lastExceed(7.1, 10.0) + 0.1;     % recovery after push 2 (9.9 N*s)
        after = t > 3.5;
        pk  = rad2deg(max(abs(X(2,after))));   % peak tilt after pushes [deg]
        px  = max(abs(p.ri*X(1,after)));       % peak ball excursion [m]
        xe  = abs(p.ri*X(1,end));              % ball distance from home at the end [m]
        J   = ts0 + tr1 + tr2 + px + xe;       % single score (lower = better)
        fprintf('  %s: balanced | ts0=%.2fs  push1=%.2fs  push2=%.2fs | peak tilt=%.1f deg  peak x=%.2f m  x_end=%.2f m | J=%.2f\n', ...
                labels{k}, ts0, tr1, tr2, pk, px, xe, J);
    end
end

%% ---------------- Plots ----------------
figure('Name','Ballbot results','Position',[100 100 900 750]);
subplot(3,1,1); hold on; grid on;
hl = gobjects(1,4);
for k = 1:4, hl(k) = plot(res{k}.t, rad2deg(res{k}.X(2,:)), 'LineWidth',1.3); end
ylabel('tilt \phi [deg]'); ylim([-65 35]); legend(hl, labels, 'AutoUpdate','off');
xline(3.5,'k:'); xline(7,'k:');
subplot(3,1,2); hold on; grid on;
for k = 1:4, plot(res{k}.t, p.ri*res{k}.X(1,:), 'LineWidth',1.3); end
ylabel('ball position x [m]');
subplot(3,1,3); hold on; grid on;
for k = 1:4, plot(res{k}.t, res{k}.U, 'LineWidth',1.3); end
ylabel('torque [N m]'); xlabel('time [s]');

%% ---------------- Animation (change index: 2=PID, 3=LQR, 4=MPC) ----------------
animate(res{4}, p, 'MPC');

%% =================== Local functions ===================
function dX = dyn(X, tau, d, p)
% Nonlinear dynamics: M(q) qdd + h(q,qd) = Q ;  d = push force [N] on body
psi = X(1); phi = X(2); dpsi = X(3); dphi = X(4); %#ok<NASGU>
M = [p.Thi + (p.mi+p.mb)*p.ri^2,   p.mb*p.l*p.ri*cos(phi);
     p.mb*p.l*p.ri*cos(phi),       p.Thb + p.mb*p.l^2];
h = [-p.mb*p.l*p.ri*sin(phi)*dphi^2;
     -p.mb*p.g*p.l*sin(phi)];
Qg = [ tau - p.Bpsi*dpsi - p.Bm*(dpsi-dphi);
      -tau + p.Bm*(dpsi-dphi)];
Qg = Qg + [0; d*p.l*cos(phi)];             % external push on the body
qdd = M \ (Qg - h);
dX = [dpsi; dphi; qdd(1); qdd(2)];
end

function d = pushForce(t)
% Pushes: 90 N for 0.1 s at 3.5 s (9 N*s) and 99 N for 0.1 s at 7 s (9.9 N*s)
d = 0;
if t >= 3.5 && t < 3.6, d = 90; end
if t >= 7.0 && t < 7.1, d = 99; end
end

function u = mpc_ctrl(x, mpc)
persistent z
f = mpc.Fm*x;
if mpc.useQP
    [useq,~,flag] = quadprog(mpc.H, f, [],[],[],[], mpc.lb, mpc.ub, [], mpc.opt);
    if flag <= 0, u = 0; else, u = useq(1); end
else
    % fallback: projected Newton for  min 0.5 z'Hz + f'z,  lb <= z <= ub
    H = mpc.H;  lb = mpc.lb;  ub = mpc.ub;
    if isempty(z) || numel(z) ~= numel(f), z = zeros(size(f)); end
    z = min(max(z, lb), ub);
    for it = 1:30
        g   = H*z + f;
        act = (z <= lb+1e-9 & g > 0) | (z >= ub-1e-9 & g < 0);   % variables stuck at a bound
        fr  = ~act;
        if norm(g(fr)) < 1e-6, break; end
        dz = zeros(size(z));
        dz(fr) = -H(fr,fr) \ g(fr);
        al = 1;  c0 = 0.5*z'*H*z + f'*z;
        for ls = 1:25                                             % backtracking line search
            zn = min(max(z + al*dz, lb), ub);
            if 0.5*zn'*H*zn + f'*zn <= c0 + 1e-4*(g'*(zn - z)), break; end
            al = al/2;
        end
        z = zn;
    end
    u = z(1);
    z = [z(2:end); z(end)];                                       % warm start for next step
end
end

function [t,X,U] = simulate(ctrl, p, Ts, Tend, X0)
steps = round(Tend/Ts);
t = zeros(1,steps); X = zeros(4,steps); U = zeros(1,steps);
x = X0;
odeopt = odeset('RelTol',1e-8,'AbsTol',1e-10);
for k = 1:steps
    tk  = (k-1)*Ts;
    tau = max(-p.tauMax, min(p.tauMax, ctrl(x,tk)));   % torque saturation
    d   = pushForce(tk);
    [~,y] = ode45(@(~,xx) dyn(xx,tau,d,p), [0 Ts], x, odeopt);
    x = y(end,:)';
    t(k) = tk; X(:,k) = x; U(k) = tau;
    if abs(x(2)) > deg2rad(60)           % fell over
        t = t(1:k); X = X(:,1:k); U = U(1:k);
        return
    end
end
end

function animate(r, p, ttl)
figure('Name',['Animation - ' ttl],'Position',[200 100 700 500]);
for k = 1:3:numel(r.t)
    clf; hold on; axis equal; grid on;
    xb = p.ri*r.X(1,k);  phi = r.X(2,k);
    th = linspace(0,2*pi,60);
    plot(xb + p.ri*cos(th), p.ri + p.ri*sin(th), 'Color',[0.85 0.4 0.1],'LineWidth',2); % ball
    top = [xb + 2*p.l*sin(phi), p.ri + 2*p.l*cos(phi)];
    plot([xb top(1)], [p.ri top(2)], 'k-','LineWidth',6);                             % body
    plot(xb + p.l*sin(phi), p.ri + p.l*cos(phi), 'ro','MarkerFaceColor','r');         % COM
    plot([-1.5 1.5],[0 0],'k-');
    xlim([-1.5 1.5]); ylim([-0.1 0.9]);
    title(sprintf('%s   t = %.2f s   tilt = %.1f deg', ttl, r.t(k), rad2deg(phi)));
    drawnow limitrate;
end
end
