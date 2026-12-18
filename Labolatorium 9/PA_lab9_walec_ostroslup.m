clc
clear all
close all

%% Dane z Lab 4 - walec i ostrosłup

R1 = 1.9544;
H1 = 3;
C1 = 1.8257;
A2 = 1.47044;
B2 = 4.08042;
H2 = 10;
C2 = 0.745356;

%% Punkt pracy

h20 = H2/2;
q0 = C2*sqrt(h20);
h10 = (q0/C1)^2;

%% Parametry modelu zlinearyzowanego z Lab 4

T1 = 2*pi*R1^2*sqrt(h10)/C1;
T2 = 2*A2*B2*h20^(5/2)/(H2^2*C2);
T3 = 0.3*min(T1,T2);
k = 2*sqrt(h20)/C2;

s = tf('s');

sys=k/((1+T1*s)*(1+T2*s)*(1+T3*s));


%% zad1

dh20 = 0.2 * h20;

a1 = 0.1;
a2 = 0.001;
a3 = 0.5;

delta1 = 0.05;
delta2 = 0.1;
delta3 = 0.5;

beta1 = 15;
beta2 = 0.7;
beta3 = 1.5;

ks1 = 10;
ks2 = 5;
ks3 = 2;

Tm1 = 10;
Tm2 = 5;
Tm3 = 1;

Ts1 = 5;
Ts2 = 10;
Ts3 = 15;

K11 = ks1/(1+s*Ts1);
K12 = ks2/(1+s*Ts1);
K13 = ks3/(1+s*Ts1);
K21 = 1/(s*Tm1);

K14 = ks1/(1+s*Ts2);
K15 = ks1/(1+s*Ts3);

K22 = 1/(s*Tm2);
K23 = 1/(s*Tm3);

sim('sim_PA_lab9_zad1.mdl');

figure (1)
hold on
plot(tout, simout);
plot(tout, simout1);
plot(tout, simout2);
hold off
legend('a=0.1', 'a=0.001', 'a=0.5');
title('zmiana parameru a');

figure (2)
hold on
plot(tout, simout3);
plot(tout, simout4);
plot(tout, simout5);
hold off
legend('delta=0.05', 'delta=0.1', 'delta=0.5');
title('zmiana parameru delta');

figure (3)
hold on
plot(tout, simout6);
plot(tout, simout7);
plot(tout, simout8);
hold off
legend('beta=15', 'beta=0.7', 'beta=1.5');
title('zmiana parameru beta');

figure (4)
hold on
plot(tout, simout9);
plot(tout, simout10);
plot(tout, simout11);
hold off
legend('ks=10', 'ks=5', 'ks=2');
title('zmiana parameru ks');

figure (5)
hold on
plot(tout, simout12);
plot(tout, simout13);
plot(tout, simout14);
hold off
legend('Ts=5', 'Ts=10', 'Ts=15');
title('zmiana parameru Ts');

figure (6)
hold on
plot(tout, simout15);
plot(tout, simout16);
plot(tout, simout17);
hold off
legend('Tm=10', 'Tm=5', 'Tm=1');
title('zmiana parameru Tm');

%% zad2

[y,t] = step(sys, 0:0.05:150);

i1 = find(y >= 0.632*k,1);
i2 = find(y >= 0.283*k,1);

t1 = interp1(y(i1-1:i1), t(i1-1:i1), 0.632*k);
t2 = interp1(y(i2-1:i2), t(i2-1:i2), 0.283*k);

T = 1.5*(t1-t2)
To = t1-T

% Nastawy regulatora PI - kryterium QDR
kr = 0.9*T/(k*To)
Ti = 3.33*To

% Parametry regulatora krokowego
Ts = Ti;
Tm = 3;
ks = Ts/(kr*Tm)

% Transmitancje regulatora krokowego
K1 = ks/(1+s*Ts);
K2 = 1/(s*Tm);

% Transmitancja regulatora PI
KPI = kr*(1+1/(s*Ti));

sim('sim_PA_lab9_zad2.mdl');

figure (7)
hold on
plot(tout, simout18);
plot(tout, simout19);
hold off
legend('krokowy', 'PI');
title('porownanie y');
grid on;

figure (8)
hold on
plot(tout, simout20);
plot(tout, simout21);
hold off
legend('krokowy', 'PI');
title('porownanie u');
grid on;

figure (9)
hold on
plot(tout, simout22);
plot(tout, simout23);
hold off
legend('krokowy', 'PI');
title('porownanie');
grid on;


%%zad3
figure (10)
hold on
plot(tout, simout29);
plot(tout, simout25);
plot(tout, simout27);

hold off
legend('1(t)', 't*1(t)', 't^2*1(t)');
title('porownanie y');
grid on;

figure (11)
hold on
plot(tout, simout28);
plot(tout, simout24);
plot(tout, simout26);

hold off
legend('1(t)', 't*1(t)', 't^2*1(t)');
title('porownanie e(t)');
grid on;

figure(12)
hold on
plot(tout, simout3_1ster1);
plot(tout, simout3_1ster2);
plot(tout, simout3_1ster3);
hold off
legend('1(t)', 't*1(t)', 't^2*1(t)');
title('Porownanie u(t)');
grid on;
