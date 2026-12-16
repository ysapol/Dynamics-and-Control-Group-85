%% 4DB00 Deliverable 4 Group 85

s = tf('s');
G = (0.83*s^2 + 3.2*s + 120) / (s^4 + 5.6*s^3 + 230*s^2 + 560*s + 1.2e4);

%% Question a)

p = pole(G)                      % poles of G(s)
max(real(p))                     % must be < 0 for stability
isstable(G)                      % 1 = stable

%% Question b) - Impulse response on [0, 12]s

t = linspace(0, 12, 5000);
[y, t] = impulse(G, t);
figure
plot(t, y, 'b', 'LineWidth', 1.5); grid on
xlim([0 12])
xlabel('Time [s]'); ylabel('\phi_1 [rad]')
title('Impulse response of G(s)')
exportgraphics(gcf, 'impulse_G.eps', 'ContentType', 'vector');