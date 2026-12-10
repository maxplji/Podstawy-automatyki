clear all;
close all;
clc;

%% Dane z Lab 4 - walec i ostroslup
R1 = 1.9544;
H1 = 3;
C1 = 1.8257;
A2 = 1.47044;
B2 = 4.08042;
H2 = 10;
C2 = 0.745356;

% Punkt pracy
h20 = H2/2;
q0 = C2*sqrt(h20);
h10 = (q0/C1)^2;

%% Parametry modelu zlinearyzowanego z Lab 4
T1 = 2*pi*R1^2*sqrt(h10)/C1;
T2 = 2*A2*B2*h20^(5/2)/(H2^2*C2);
T3 = 0.3*min(T1,T2);
K = 2*sqrt(h20)/C2;

s = tf('s');
Km = K/((T1*s + 1)*(T2*s + 1));
Kw = 1/(T3*s + 1);
Ko = Km*Kw;

%Dobór różnych a
a = [0.1 0.01 0.005 0.001];
deltah20 = 0.1*h20;
Beta = deltah20/K;
Tf = 30;
Kf = 1/((s*Tf + 1)^2);

%% Nastawy PID QDR z Lab 4, pkt 1.2
kr = 0.4566535915;
Ti = 15.4392529051;
Td = Ti/4;
TF_PID = 0.02*Td;
K_PID = kr*(1 + 1/(Ti*s) + Td*s/(1 + TF_PID*s));

% Dla QDR Ti = 4*Td. W korekcji zmniejszamy Td o 1%,
% aby otrzymac dwie rozne stale czasowe Tp1 i Tp2.
Td_kor = 0.99*Td;
roznica = sqrt(Ti^2 - 4*Ti*Td_kor);
Tp1 = (Ti - roznica)/2;
Tp2 = (Ti + roznica)/2;
kp = Ti/(kr*(Tp2 - Tp1));

K1 = kp/(1 + s*Tp1);
K2 = kp/(1 + s*Tp2);

%% Symulacja
w = deltah20*[1/3 2/3 1/2 3/2];
out = sim('PALab8s.slx');
tout = out.tout;

%% I.1. Cztery wartości zadane
odpowiedzi = {out.yw1a1, out.yw2a1, out.yw3a1, out.yw4a1};
opisy_w = {'deltah20/3', '2*deltah20/3', 'deltah20/2', '3*deltah20/2'};

figure('Name', 'I.1. Wpływ wartości zadanej');
tiledlayout(2, 2);

for nr = 1:4
    nexttile;
    hold on;
    plot(tout, odpowiedzi{nr}(:,2), 'b-');
    plot(tout, odpowiedzi{nr}(:,1), 'r-');
    yline(w(nr), '--m');
    yline(w(nr) + a(1), ':');
    yline(w(nr) - a(1), ':');
    hold off;

    grid on;
    title(['\Delta w = ', opisy_w{nr}]);
    xlabel('Czas [s]');
    ylabel('Odchyłka poziomu [m]');
    legend('\Delta y', '\Delta y po filtrze', '\Delta w', ...
           '\Delta w + a', '\Delta w - a', 'Location', 'best');
end

%% I.2. Wpływ histerezy przy stałej wartości zadanej
figure('Name', 'I.2. Wpływ histerezy');
plot(tout, out.yw3a1_, tout, out.yw3a2_, ...
     tout, out.yw3a3_, tout, out.yw3a4_);
hold on;
yline(w(3), '--');
hold off;

grid on;
title('\Delta w = deltah20/2');
xlabel('Czas [s]');
ylabel('\Delta y [m]');
legend('a = 0.1', 'a = 0.01', 'a = 0.005', 'a = 0.001', ...
       '\Delta w', 'Location', 'best');

%% II.3. Porównanie przekaźnika z korekcją i PID
y_kor = {out.yw1a1_2, out.yw2a1_2, out.yw3a1_2, out.yw4a1_2};
y_pid = {out.yw1a1_3, out.yw2a1_3, out.yw3a_3, out.yw4a1_3};
u_kor = {out.uw1a1_2, out.uw2a1_2, out.uw3a1_2, out.uw4a1_2};
u_pid = {out.uw1a1_3, out.uw2a1_3, out.uw3a1_3, out.uw4a1_3};

for nr = 1:4
    figure('Name', sprintf('II.3. Porównanie dla w%d', nr));
    tiledlayout(2, 1);

    nexttile;
    plot(tout, y_kor{nr}, tout, y_pid{nr});
    hold on;
    yline(w(nr), '--');
    hold off;
    grid on;
    title(['\Delta w = ', opisy_w{nr}]);
    xlabel('Czas [s]');
    ylabel('\Delta y [m]');
    legend('Przekaźnik z korekcją', 'PID', '\Delta w', 'Location', 'best');

    nexttile;
    plot(tout, u_kor{nr}, tout, u_pid{nr});
    grid on;
    xlabel('Czas [s]');
    ylabel('\Delta u');
    legend('Przekaźnik z korekcją', 'PID', 'Location', 'best');
end

%% II.4. Dwa skoki wartości zadanej
% Do wykonania po ustawieniu drugiego skoku na deltah20 w Simulinku.
% Porównać przebiegi dla różnych wartości a.
