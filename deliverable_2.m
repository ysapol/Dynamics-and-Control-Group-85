clear; clc;

%% FROM DELIVERABLE 1
% Parameters (parametric, no values)
syms m_b m_c m_h J_h2 L23 phi_h3 g real
syms k_y k_phi k_PD d_x d_phi d_PD real
syms y_ref phi_ref x_PDref real

% Coordinates, velocities, and accelerations
syms x phi y real                % x, phi: generalized coordinates, y: prescribed
syms xdot phidot ydot real       % first derivatives
syms xddot phiddot yddot real    % second derivatives
syms M_phi real                  % actuator moment (input)

q    = [x; phi];
qd   = [xdot; phidot];
phi3 = phi - phi_h3;

% 1b) Kinetic energy
T = 1/2*(m_c + m_h)*(xdot^2 + ydot^2) ...
    + 1/2*m_b*ydot^2 ...
    + 1/2*J_h2*phidot^2 ...
    + m_h*L23*phidot*(ydot*cos(phi3) - xdot*sin(phi3));

% 1c) Potential energy
V = (m_b + m_c + m_h)*g*y + m_h*g*L23*sin(phi3) ...
    + 1/2*k_y*(y - y_ref)^2 ...
    + 1/2*k_phi*(phi - phi_ref)^2 ...
    + 1/2*k_PD*(x - x_PDref)^2;

% 1d) Generalized non-potential forces
f_np = [-(d_x + d_PD)*xdot;
    M_phi - d_phi*phidot];

% Lagrange's equations: (T_qdot^T)' - T_q^T + V_q^T = f^np
T_qd = jacobian(T, qd);    % 1x2
T_q  = jacobian(T, q);     % 1x2
V_q  = jacobian(V, q);     % 1x2

% Time derivative via chain rule: d/dt f(q, y, qd, ydot) 
vars  = [x, phi, y, xdot, phidot, ydot];
varsd = [xdot, phidot, ydot, xddot, phiddot, yddot];
dT_qd = (jacobian(T_qd, vars) * varsd.').';  % 1x2, with time derivative applied

EoM_lhs = dT_qd.' - T_q.' + V_q.';     % 2x1
EoM     = simplify(EoM_lhs - f_np);    % = 0

qdd = [xddot; phiddot];

%% ===== Deliverable 2 =====
% 2c.1) Numeric parameter values (fill in from the assignment / parameter file)

%% Parameters from Table 1

par_syms = [m_b m_c m_h J_h2 L23 phi_h3 g k_y k_phi k_PD d_x d_phi d_PD y_ref phi_ref x_PDref];
par_vals = [NaN 2 0.7 1.2 0.05 2*pi/3 9.81 NaN 100 380 0.5 2 10 NaN -pi/2 0.5];   % same order as par_syms, e.g. [1.2 0.8 ...]

%% 2c.2) Equilibrium positions: M_phi = 0, y = ydot = yddot = 0, all q-derivatives = 0
% Eq. 1 -> x0 = x_PDref ; Eq. 2 -> scalar transcendental equation in phi
x0 = double(subs(x_PDref, par_syms, par_vals));   % check it lies in [Wc/2, Lb - Wc/2]

% h  = matlabFunction(subs(V_q(2), [x y], [x0 0]).' , 'Vars', phi); %#ok<NASGU>
Vphi = subs(V_q(2), par_syms, par_vals);            % dV/dphi (y does not appear)
Vphi = matlabFunction(Vphi, 'Vars', phi);

% find all roots on [-pi, pi] by scanning for sign changes
phiGrid = linspace(-pi, pi, 2001);
vals    = Vphi(phiGrid);
phi_eq  = [];
for i = 1:numel(phiGrid)-1
    if vals(i) == 0
        phi_eq(end+1) = phiGrid(i);
    elseif vals(i)*vals(i+1) < 0
        phi_eq(end+1) = fzero(Vphi, [phiGrid(i) phiGrid(i+1)]);
    end
end
q_eq = [x0*ones(size(phi_eq)); phi_eq];
disp('Equilibrium positions [x; phi] (rows = x, phi):'); disp(round(q_eq,3))

%% 2c.3) Stability: Hessian of V at each equilibrium must be positive definite
K_V = jacobian(V_q.', q);                          % d2V/dq2
for i = 1:size(q_eq,2)
    Ki = double(subs(K_V, [par_syms x phi], [par_vals q_eq(:,i).']));
    ev = eig(Ki);
    fprintf('q0 = [%.3f, %.3f]: eig(K) = [%.3f, %.3f] -> %s\n', q_eq(1,i), q_eq(2,i), ev(1), ev(2), ...
        ternary(all(ev>0),'STABLE','UNSTABLE'));
end

%% 2c.4) Linearization around the stable equilibrium closest to [0.5; -pi/2]
q_target = [0.5; -pi/2];
stable = [];
for i = 1:size(q_eq,2)
    Ki = double(subs(K_V, [par_syms x phi], [par_vals q_eq(:,i).']));
    if all(eig(Ki) > 0), stable(end+1) = i; end
end
[~, k] = min(vecnorm(q_eq(:,stable) - q_target));
q0 = q_eq(:, stable(k));
disp('Chosen q0 ='); disp(q0)

% symbolic equilibrium (parametric): x0 = x_PDref, phi0 = phi0 (symbol)
syms phi0 real
% eqPt  = struct('x',x_PDref,'phi',phi0);
at_eq = @(E) subs(E, [x phi xdot phidot ydot yddot xddot phiddot y], ...
    [x_PDref phi0 0 0 0 0 0 0 0]);

M0   = simplify(at_eq(jacobian(EoM, qdd)));                  % mass matrix
D0   = simplify(at_eq(jacobian(EoM, qd)));                   % damping matrix
K0   = simplify(at_eq(jacobian(V_q.', q)));                  % potential stiffness
Ktot = simplify(at_eq(jacobian(EoM, q)));                    % total stiffness
K0np = simplify(Ktot - K0);                                  % non-potential stiffness (expect 0)
f_t  = [0; M_phi - m_h*L23*cos(phi0 - phi_h3)*yddot];        % input forces (yddot = s_dd_pd)

latex(M0); disp(M0)
latex(D0); disp(D0)
latex(K0); disp(K0)
latex(K0np); disp(K0np)
latex(f_t); disp(f_t)

% Numeric matrices for the simulation of the linear system
subsAll = @(E) double(subs(E, [par_syms phi0], [par_vals q0(2)]));
M0n = subsAll(M0); D0n = subsAll(D0); K0n = subsAll(K0 + K0np);

M0n = subsAll(M0); 
D0n = subsAll(D0); 
K0n = subsAll(K0 + K0np);

function out = ternary(c,a,b), if c, out=a; else, out=b; end, end

%% ===== Deliverable 2d: Linear vs Nonlinear simulation =====

% Fill missing parameter values from Table 1 if still NaN
par_vals(1)  = 5;      % m_b
par_vals(8)  = 20;     % k_y
par_vals(14) = 1.2;    % y_ref

%% Recompute numeric matrices (safe)
M0n = subsAll(M0);
D0n = subsAll(D0);
K0n = subsAll(K0 + K0np);

%% ---------- NONLINEAR MODEL ----------

Mnl = jacobian(EoM,qdd);
Fnl = simplify(EoM - Mnl*qdd);

Mfun = matlabFunction( ...
    subs(Mnl,[par_syms M_phi y ydot yddot], ...
              [par_vals 0 0 0 0]), ...
    'Vars',{x,phi,xdot,phidot});

Ffun = matlabFunction( ...
    subs(Fnl,[par_syms M_phi y ydot yddot], ...
              [par_vals 0 0 0 0]), ...
    'Vars',{x,phi,xdot,phidot});

nonlin_rhs = @(t,z) [ ...
    z(3);
    z(4);
    -Mfun(z(1),z(2),z(3),z(4)) \ ...
     Ffun(z(1),z(2),z(3),z(4))
];

%% Initial conditions from assignment

q_init  = [0.35; -pi/4];
qd_init = [0; 0];

z0_nl = [q_init; qd_init];

%% Simulate nonlinear system

[t_nl,z_nl] = ode45(nonlin_rhs,[0 10],z0_nl);

x_nl   = z_nl(:,1);
phi_nl = z_nl(:,2);

%% ---------- LINEAR MODEL ----------

A = [ zeros(2) eye(2);
     -M0n\K0n -M0n\D0n ];

B = zeros(4,1);
C = eye(4);
D = zeros(4,1);

sys = ss(A,B,C,D);

% Relative coordinates around equilibrium
q10 = q_init - q0;

x0_lin = [
    q10;
    qd_init
];

t_lin = linspace(0,10,2000);
u_lin = zeros(size(t_lin));

[~,~,x_lin] = lsim(sys,u_lin,t_lin,x0_lin);

% Convert back to absolute coordinates
x_lin_abs   = x_lin(:,1) + q0(1);
phi_lin_abs = x_lin(:,2) + q0(2);

%% ---------- Plot x(t) ----------

figure
plot(t_nl,x_nl,'b','LineWidth',2)
hold on
plot(t_lin,x_lin_abs,'r--','LineWidth',2)

grid on
xlim([0 10])
ylim([0.285 0.616])

xlabel('Time [s]')
ylabel('x [m]')
title('Carriage Position')
legend('Nonlinear','Linearized','Location','best')

%% ---------- Plot phi(t) ----------

figure
plot(t_nl,phi_nl,'b','LineWidth',2)
hold on
plot(t_lin,phi_lin_abs,'r--','LineWidth',2)

grid on
xlim([0 10])
ylim([-2.238 -0.418])

xlabel('Time [s]')
ylabel('\phi [rad]')
title('Milling Head Angle')
legend('Nonlinear','Linearized','Location','best')

%% ---------- Quantitative comparison ----------

x_lin_interp   = interp1(t_lin,x_lin_abs,t_nl);
phi_lin_interp = interp1(t_lin,phi_lin_abs,t_nl);

err_x   = max(abs(x_nl - x_lin_interp));
err_phi = max(abs(phi_nl - phi_lin_interp));

fprintf('\nMaximum x deviation between models   : %.6f m\n',err_x);
fprintf('Maximum phi deviation between models : %.6f rad\n',err_phi);