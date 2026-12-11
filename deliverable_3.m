%% 4DB00 Deliverable 3 Group 85

%% Undamped system
par_vals_u = par_vals;
par_vals_u([11 12 13]) = 0;            % d_x, d_phi, d_PD = 0

subsU = @(E) double(subs(E, [par_syms phi0], [par_vals_u q0(2)]));
M0u = subsU(M0);
D0u = subsU(D0);                       % should be 0
K0u = subsU(K0 + K0np);

%% Question a)
[U, Lam] = eig(K0u, M0u);
[lam, idx] = sort(diag(Lam));
U = U(:, idx);
omega = sqrt(lam);

w1 = omega(1)
w2 = omega(2)
u1 = U(:, 1)
u2 = U(:, 2)

%% Question b)
A   = [zeros(2) eye(2); -M0u\K0u -M0u\D0u];
sys = ss(A, zeros(4,1), eye(4), zeros(4,1));

q10 = [0.1*[0.0085; -0.9127], 0.1*[-0.6085; -0.0216], ...
       [0; 0.12], [2e-3; 0.06]];       % initial conditions
lims = [-0.0035 0.0035 -0.13 0.13;
        -0.065  0.065  -0.003 0.003;
        -0.0035 0.0035 -0.13 0.13;
        -0.0035 0.0035 -0.13 0.13];

t = linspace(0, 20, 20001);
u = zeros(size(t));

for k = 1:4
    z0 = [q10(:, k); 0; 0];
    [~, ~, Z] = lsim(sys, u, t, z0);

    figure
    plot(Z(:,1), Z(:,2), 'b')
    grid on
    xlim(lims(k, 1:2)); ylim(lims(k, 3:4));
    xlabel('x_1 [m]'); ylabel('\phi_1 [rad]')
    title(sprintf('Trajectory %d', k))

    exportgraphics(gcf, sprintf('traj%d.eps', k), 'ContentType', 'vector');
end

%% Question c)
% q1(t) = c1*u1*cos(w1*t) + c2*u2*cos(w2*t)
for k = 1:4
    c = U.' * M0u * q10(:, k)
end

%% Question d)
omega_exc = w2;

simOut_d = sim('Deliverable3_Nonlinear');

t_d   = simOut_d.x_t.Time;
x_d   = squeeze(simOut_d.x_t.Data);
phi_d = squeeze(simOut_d.phi_t.Data);

figure
plot(t_d,x_d,'r','LineWidth',1.5)
grid on
xlabel('t [s]')
ylabel('x [m]')
title('Position of the carriage')

xlim([0 3.8])
ylim([0.489 0.511])

figure
plot(t_d,phi_d,'r','LineWidth',1.5)
grid on
xlabel('t [s]')
ylabel('\phi [rad]')
title('Absolute angle of the milling head')

xlim([0 3.8])
ylim([-2.24 -0.868])

%% Question e)
omega_exc = 1.2*w2;

simOut_e = sim('Deliverable3_Nonlinear');

t_e   = simOut_e.x_t.Time;
x_e   = squeeze(simOut_e.x_t.Data);
phi_e = squeeze(simOut_e.phi_t.Data);

figure
plot(t_d,x_d,'r','LineWidth',1.5)
hold on
plot(t_e,x_e,'b','LineWidth',1.5)
grid on
xlabel('t [s]')
ylabel('x [m]')
title('Comparison of carriage position')
legend('\omega_2','1.2\omega_2','Location','northeast')

figure
plot(t_d,phi_d,'r','LineWidth',1.5)
hold on
plot(t_e,phi_e,'b','LineWidth',1.5)
grid on
xlabel('t [s]')
ylabel('\phi [rad]')
title('Comparison of milling head angle')
legend('\omega_2','1.2\omega_2','Location','northeast')

idx_d = t_d > 1;
idx_e = t_e > 1;

A_d = (max(phi_d(idx_d)) - min(phi_d(idx_d)))/2;
A_e = (max(phi_e(idx_e)) - min(phi_e(idx_e)))/2;

fprintf('\nQuestion e\n');
fprintf('Amplitude at w2      = %.6f rad\n',A_d);
fprintf('Amplitude at 1.2*w2  = %.6f rad\n',A_e);
fprintf('Amplitude ratio      = %.3f\n',A_d/A_e);