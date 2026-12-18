%% 4DB00 Deliverable 4 Group 85
clear; clc; close all

s = tf('s');
G = (0.83*s^2 + 3.2*s + 120) / (s^4 + 5.6*s^3 + 230*s^2 + 560*s + 1.2e4);

% Colours used in the figures
c1 = [0 0.447 0.741]; c2 = [0.851 0.325 0.098]; c3 = [0.929 0.694 0.125];

%% Question a) - Stability of G(s)
p = pole(G)                      % poles of G(s)
max(real(p))                     % must be < 0 for stability
isstable(G)                      % 1 = stable

%% Question b) - Impulse response on [0, 12] s
t = linspace(0, 12, 5000);
[y, t] = impulse(G, t);
figure
plot(t, y, 'b', 'LineWidth', 1.5); grid on
xlim([0 12])
xlabel('Time [s]'); ylabel('\phi_1 [rad]')
title('Impulse response of G(s)')
exportgraphics(gcf, 'impulse_G.eps', 'ContentType', 'vector');

%% Question c) - Stability of the closed loop with P controllers
P1 = 100; P2 = 300; P3 = 10000;

T1 = feedback(P1*G, 1);          % T = PG/(1+PG)
T2 = feedback(P2*G, 1);
T3 = feedback(P3*G, 1);

T1_poles = pole(T1)
T2_poles = pole(T2)
T3_poles = pole(T3)
isstable(T1), isstable(T2), isstable(T3)

%% Question d) - Step responses on [0, 20] s
t = linspace(0, 20, 20000);
[y1, ~] = step(T1, t);
[y2, ~] = step(T2, t);
[y3, ~] = step(T3, t);

figure('Position', [100 100 800 460]); hold on
plot(t, y3, 'Color', c3, 'LineWidth', 1);     % P3 drawn first (fast oscillation)
plot(t, y1, 'Color', c1, 'LineWidth', 2);
plot(t, y2, 'Color', c2, 'LineWidth', 2);
yline(dcgain(T1), '--', 'Color', c1);
yline(dcgain(T2), '--', 'Color', c2);
yline(dcgain(T3), '--', 'Color', c3);
grid on; xlim([0 20]); ylim([0 2.1])
xlabel('Time (s)'); ylabel('Amplitude')
title('Closed-loop step responses for C(s) = P')
legend('P_3 = 10000', 'P_1 = 100', 'P_2 = 300', 'Location', 'northeast', 'NumColumns', 3);
exportgraphics(gcf, 'step_P.eps', 'ContentType', 'vector');

% Final values (final value theorem: P*G(0)/(1+P*G(0)), G(0) = 0.01)
fv1 = dcgain(T1)                 % 0.5
fv2 = dcgain(T2)                 % 0.75
fv3 = dcgain(T3)                 % 0.99

%% Question e) - Pole-zero map
p1 = pole(T1); p2 = pole(T2); p3 = pole(T3);
z  = zero(T1);                   % zeros are independent of P

figure('Position', [100 100 800 580]); hold on
plot(real(p1), imag(p1), 'x', 'Color', c1, 'LineWidth', 2, 'MarkerSize', 10);
plot(real(p2), imag(p2), 'x', 'Color', c2, 'LineWidth', 2, 'MarkerSize', 10);
plot(real(p3), imag(p3), 'x', 'Color', c3, 'LineWidth', 2, 'MarkerSize', 10);
plot(real(z),  imag(z),  'ko', 'LineWidth', 1.5, 'MarkerSize', 9);
xline(0, 'k');
xlim([-2.8 0.014]); ylim([-100 100]);
xlabel('Real axis (s^{-1})'); ylabel('Imaginary axis (s^{-1})');
title('Pole-zero map of the closed-loop systems'); grid on
legend('poles, P_1 = 100', 'poles, P_2 = 300', 'poles, P_3 = 10000', 'zeros (all cases)', ...
       'Location', 'southoutside', 'NumColumns', 2);
exportgraphics(gcf, 'pzmap_P.eps', 'ContentType', 'vector');

% Zoom on the poles close to the zeros
ylim([-20 20]);
title('Zoom: poles near the zeros')
exportgraphics(gcf, 'pzmap_P_zoom.eps', 'ContentType', 'vector');

% Overshoot, settling time (2 %) and damping of the closed-loop poles
info1 = stepinfo(T1); info2 = stepinfo(T2); info3 = stepinfo(T3);
OS = [info1.Overshoot, info2.Overshoot, info3.Overshoot]          % [%]
Ts = [info1.SettlingTime, info2.SettlingTime, info3.SettlingTime] % [s]
damp(T1); damp(T2); damp(T3);

%% Question f) - PD controller vs. P2, step response on [0, 2.9] s
C_PD = 11*s + 230;
T_PD = feedback(C_PD*G, 1);

t = linspace(0, 2.9, 20000);
[yPD, ~] = step(T_PD, t);
[y2,  ~] = step(T2,   t);

figure('Position', [100 100 800 460]); hold on
plot(t, y2,  'Color', c2, 'LineWidth', 2);
plot(t, yPD, 'Color', c1, 'LineWidth', 2);
yline(dcgain(T2),   '--', 'Color', c2);
yline(dcgain(T_PD), '--', 'Color', c1);
grid on; xlim([0 2.9]); ylim([0 1.5])
xlabel('Time (s)'); ylabel('Amplitude')
title('Closed-loop step responses: PD controller vs. P_2')
legend('C(s) = P_2 = 300', 'C(s) = 11s + 230 (PD)', 'Location', 'northeast');
exportgraphics(gcf, 'step_PD.eps', 'ContentType', 'vector');

fv_PD = dcgain(T_PD)             % 230*0.01/(1+230*0.01) = 0.697

%% Question g) - Pole-zero map PD vs. P2
pPD = pole(T_PD); zPD = zero(T_PD);
p2  = pole(T2);   z2  = zero(T2);

figure('Position', [100 100 800 580]); hold on
plot(real(p2),  imag(p2),  'x', 'Color', c2, 'LineWidth', 2, 'MarkerSize', 10);
plot(real(pPD), imag(pPD), 'x', 'Color', c1, 'LineWidth', 2, 'MarkerSize', 10);
plot(real(z2),  imag(z2),  'ko', 'LineWidth', 1.5, 'MarkerSize', 9);   % zeros of G(s); extra PD zero at -20.9 is outside the window
xline(0, 'k');
xlim([-6.2 -0.14]); ylim([-20 20]);
xlabel('Real axis (s^{-1})'); ylabel('Imaginary axis (s^{-1})');
title('Pole-zero map: PD controller vs. P_2'); grid on
legend('poles, C = P_2', 'poles, C = 11s+230', 'zeros of G(s)', ...
       'Location', 'southoutside', 'NumColumns', 2);
exportgraphics(gcf, 'pzmap_PD.eps', 'ContentType', 'vector');

infoPD = stepinfo(T_PD); info2 = stepinfo(T2);
OS = [info2.Overshoot,    infoPD.Overshoot]       % [%]
Ts = [info2.SettlingTime, infoPD.SettlingTime]    % [s]
damp(T2); damp(T_PD);
