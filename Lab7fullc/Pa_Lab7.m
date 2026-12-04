clc
clear
close all

%% Obiekt z laboratoriow 4-6: walec i ostroslup
R1 = 1.9544;
H1 = 3;
C1 = 1.8257;
A2 = 1.47044;
B2 = 4.08042;
H2 = 10;
C2 = 0.745356;

h20 = 0.5*H2;
qwe0 = C2*sqrt(h20);
h10 = (qwe0/C1)^2;
k = 2*sqrt(h20)/C2;
T1 = 2*pi*R1^2*sqrt(h10)/C1;
T2 = 2*A2*B2*sqrt(h20)*h20^2/(H2^2*C2);
T3 = 0.3*min(T1,T2);

s = tf('s');
D = (1+T1*s)*(1+T2*s)*(1+T3*s);
sys = k/D;

fprintf('\nOBIEKT: WALEC I OSTROSLUP\n');
fprintf('h10 = %.6f; h20 = %.6f; qwe0 = %.6f\n',h10,h20,qwe0);
fprintf('k = %.6f; T1 = %.6f s; T2 = %.6f s; T3 = %.6f s\n',k,T1,T2,T3);

%% Ustawienia do sprawdzenia z wymaganiami prowadzacego
% Parametry Gm sa przykladami z kodu kolegow, a nie narzuconymi wymaganiami.
% Kazdy wiersz: [mu, xi, omega_n]. Wzmocnienie statyczne Gm wynosi 1.
parametry_Gm = [2.75 1.5842 0.565; ...
               1.00 0.16848 0.862];
nazwy_Gm = {'Gm aperiodyczny','Gm oscylacyjny'};

% Punkt 3: poczatkowe kryterium zapasu fazy. Zmien, jesli prowadzacy poda inne.
PM_zadany = 60;
beta = 0.1*min([T1 T2 T3]);
tc = 0.01;

%% Punkt 0 - wplyw parametrow modelu odniesienia
mu_test = [0.2 0.5 1 3 6];
xi_test = [0.02 0.07 0.5 1 2];
wn_test = [0.1 0.5 1 2 3];
modele_mu = cell(1,5);
modele_xi = cell(1,5);
modele_wn = cell(1,5);
for i = 1:5
    modele_mu{i} = modelOdniesienia(mu_test(i),1,1,s);
    modele_xi{i} = modelOdniesienia(1,xi_test(i),1,s);
    modele_wn{i} = modelOdniesienia(1,0.1,wn_test(i),s);
end
rysujModele(1,modele_mu,compose('mu = %.2g s',mu_test), ...
    'Punkt 0 - zmiana mu');
rysujModele(2,modele_xi,compose('xi = %.2g',xi_test), ...
    'Punkt 0 - zmiana wspolczynnika tlumienia xi');
rysujModele(3,modele_wn,compose('omega_n = %.2g rad/s',wn_test), ...
    'Punkt 0 - zmiana czestosci wlasnej omega_n');

%% Modele odniesienia do punktow 1-3
Gm1 = modelOdniesienia(parametry_Gm(1,1),parametry_Gm(1,2),parametry_Gm(1,3),s);
Gm2 = modelOdniesienia(parametry_Gm(2,1),parametry_Gm(2,2),parametry_Gm(2,3),s);
Gm = {Gm1,Gm2};
info1 = stepinfo(Gm1,'SettlingTimeThreshold',0.02);
info2 = stepinfo(Gm2,'SettlingTimeThreshold',0.02);
tr_max = max([info1.SettlingTime info2.SettlingTime]);
assert(isfinite(tr_max) && tr_max > 0,'Sprawdz stabilnosc modeli Gm.');
t0 = ceil(2*tr_max);
tkoniec = ceil(max([200, t0+2*tr_max, t0+8*max([T1 T2 T3])]));

fprintf('\nMODELE ODNIESIENIA - USTAWIENIA POCZATKOWE\n');
for i = 1:2
    fprintf('%s: mu = %.6f s; xi = %.6f; omega_n = %.6f rad/s\n', ...
        nazwy_Gm{i},parametry_Gm(i,1),parametry_Gm(i,2),parametry_Gm(i,3));
end
fprintf('Zaklocenie jednostkowe od t0 = %.2f s (okolo 2*tr).\n',t0);
fprintf('Czas symulacji = %.2f s; krok = %.4f s.\n',tkoniec,tc);

%% Punkt 1 - struktura otwarta
Kff = minreal(Gm1/sys,1e-8);
Kff2 = minreal(Gm2/sys,1e-8);
[L,M] = tfdata(Kff,'v');
[L3,M3] = tfdata(Kff2,'v');
[L1,M1] = tfdata(sys,'v');

%% Punkt 2 - struktura zamknieta
Kr = minreal((1/sys)*Gm1/(1-Gm1),1e-8);
Kr2 = minreal((1/sys)*Gm2/(1-Gm2),1e-8);
[L2,M2] = tfdata(Kr,'v');
[L4,M4] = tfdata(Kr2,'v');

%% Punkt 3 - struktura zamknieto-otwarta: Kra i Krb
assert(PM_zadany > 0 && PM_zadany < 90,'Przyjmij 0 < PM_zadany < 90 stopni.');
assert(beta > 0,'beta musi byc dodatnia.');
% Po skroceniu obiektu: La = k*kra/(1+beta*s)^3.
% Lb = k*krb/[s*(1+beta*s)^2]. Dobor dla |L(j*wc)| = 1.
wc_a = tand((180-PM_zadany)/3)/beta;
kra = (1+(beta*wc_a)^2)^(3/2)/k;
wc_b = tand((90-PM_zadany)/2)/beta;
krb = wc_b*(1+(beta*wc_b)^2)/k;

Kra = minreal(kra*D/(1+beta*s)^3,1e-8);
Krb = minreal(krb*D/(s*(1+beta*s)^2),1e-8);
[Lra,Mra] = tfdata(Kra,'v');
[Lrb,Mrb] = tfdata(Krb,'v');
[Lm1,Mm1] = tfdata(Gm1,'v');
[Lm2,Mm2] = tfdata(Gm2,'v');

[GM_a,PM_a] = margin(minreal(Kra*sys,1e-8));
[GM_b,PM_b] = margin(minreal(Krb*sys,1e-8));
assert(isstable(feedback(Kra*sys,1)) && isstable(feedback(Krb*sys,1)), ...
    'Petla punktu 3 nie jest stabilna.');
fprintf('\nPUNKT 3 - NASTAWY I RZECZYWISTE ZAPASY\n');
fprintf('beta = %.6f s; zadany zapas fazy = %.2f stopni\n',beta,PM_zadany);
fprintf('Kra: kr = %.6f; PM = %.6f stopni; GM = %.6f (%.6f dB)\n', ...
    kra,PM_a,GM_a,20*log10(GM_a));
fprintf('Krb: kr = %.6f; PM = %.6f stopni; GM = %.6f (%.6f dB)\n', ...
    krb,PM_b,GM_b,20*log10(GM_b));

%% Symulacje: ten sam model raz bez zaklocenia, raz z zakloceniem
folder = fileparts(mfilename('fullpath'));
plik_modelu = fullfile(folder,'Pa_lab7sim.mdl');
assert(isfile(plik_modelu),'Umiesc Pa_Lab7.m i Pa_lab7sim.mdl w jednym folderze.');
load_system(plik_modelu);
model = 'Pa_lab7sim';

% Sprawdzenie torow zaklocen punktu 3 (takze w juz otwartym modelu).
galezie = {'Gm1_Kra','Gm1_Krb','Gm2_Kra','Gm2_Krb'};
for j = 1:numel(galezie)
    blok_z = [model '/z_' galezie{j}];
    blok_sum = [model '/u_' galezie{j}];
    set_param(blok_sum,'Inputs','+++');
    porty_z = get_param(blok_z,'PortHandles');
    porty_sum = get_param(blok_sum,'PortHandles');
    przewod = get_param(porty_sum.Inport(3),'Line');
    if przewod == -1
        add_line(model,porty_z.Outport(1),porty_sum.Inport(3), ...
            'autorouting','on');
    else
        assert(get_param(przewod,'SrcPortHandle') == porty_z.Outport(1), ...
            'Trzecie wejscie %s jest podlaczone do innego zrodla.',blok_sum);
    end
end


parametry = struct('L',L,'M',M,'L1',L1,'M1',M1, ...
    'L2',L2,'M2',M2,'L3',L3,'M3',M3,'L4',L4,'M4',M4, ...
    'Lm1',Lm1,'Mm1',Mm1,'Lm2',Lm2,'Mm2',Mm2, ...
    'Lra',Lra,'Mra',Mra,'Lrb',Lrb,'Mrb',Mrb,'t0',t0,'tc',tc);
bez_z = symuluj(model,parametry,tkoniec,0);
z_z = symuluj(model,parametry,tkoniec,1);

%% Transmitancje od zaklocenia na wejsciu obiektu do wyjscia
S1 = minreal(feedback(1,Kr*sys),1e-8);
S2 = minreal(feedback(1,Kr2*sys),1e-8);
Sa = minreal(feedback(1,Kra*sys),1e-8);
Sb = minreal(feedback(1,Krb*sys),1e-8);
Tz = {sys,minreal(sys*S1,1e-8),sys,minreal(sys*S2,1e-8), ...
      minreal(sys*Sa,1e-8),minreal(sys*Sb,1e-8), ...
      minreal(sys*Sa,1e-8),minreal(sys*Sb,1e-8)};

%% Wyniki i wskazniki do raportu
sygnaly_y = {'y','y1','y2','y3','y4','y5','y6','y7'};
sygnaly_u = {'u','u1','u2','u3','u4','u5','u6','u7'};
punkty = [1 2 1 2 3 3 3 3];
nr_Gm = [1 1 2 2 1 1 2 2];
opisy = {'Otwarty - aperiodyczny','Zamkniety - aperiodyczny', ...
    'Otwarty - oscylacyjny','Zamkniety - oscylacyjny', ...
    'Kra - aperiodyczny','Krb - aperiodyczny', ...
    'Kra - oscylacyjny','Krb - oscylacyjny'};
wyniki = struct([]);
Mp = zeros(8,1); tn = Mp; tr = Mp; tr_z = Mp; max_dy = Mp;
e0 = Mp; ez = Mp; ez_koniec = Mp; max_u = Mp;
for i = 1:8
    wyniki(i).opis = opisy{i};
    wyniki(i).t = bez_z.tout(:);
    wyniki(i).y0 = bez_z.get(sygnaly_y{i});
    wyniki(i).yz = z_z.get(sygnaly_y{i});
    wyniki(i).u0 = bez_z.get(sygnaly_u{i});
    wyniki(i).uz = z_z.get(sygnaly_u{i});
    wyniki(i).ym = step(Gm{nr_Gm(i)},wyniki(i).t);
    wsk = stepinfo(wyniki(i).y0,wyniki(i).t,1,'SettlingTimeThreshold',0.02);
    Mp(i) = wsk.Overshoot;
    tn(i) = wsk.RiseTime;
    tr(i) = wsk.SettlingTime;
    % e = r-y, r = 1. Transmitancja od r do y jest rowna Gm.
    e0(i) = 1-dcgain(Gm{nr_Gm(i)});
    dy_inf = dcgain(Tz{i});
    ez(i) = e0(i)-dy_inf;
    ez_koniec(i) = 1-wyniki(i).yz(end);
    [tr_z(i),max_dy(i)] = wskaznikiZaklocenia( ...
        wyniki(i).t,wyniki(i).yz-wyniki(i).y0,t0,dy_inf);
    max_u(i) = max(abs(wyniki(i).uz));
end

% Kontrola, czy zaklocenie rzeczywiscie dotarlo do obu galezi punktu 3.
assert(max(abs(wyniki(7).yz-wyniki(7).y0)) > 1e-6 && ...
       max(abs(wyniki(8).yz-wyniki(8).y0)) > 1e-6, ...
       'Brak reakcji na zaklocenie w punkcie 3. Sprawdz polaczenia i bloki Step.');

fprintf('\nUCHYB USTALONY - ANALITYCZNIE, e = r-y, zaklocenie = 1\n');
fprintf('Punkt 1: e0 = 0, ez = -k = %.6f.\n',-k);
fprintf('Punkt 2: Tz = K*(1-Gm), ez = 0.\n');
fprintf('Punkt 3, Kra: ez = -k/(1+k*kra) = %.6f.\n',-k/(1+k*kra));
fprintf('Punkt 3, Krb: regulator zawiera calkowanie, ez = 0.\n');
fprintf('Bez zaklocenia: e0 = 0 we wszystkich strukturach (dokladny model).\n');

tabela_wynikow = table(punkty(:),string(opisy(:)),Mp,tn,tr,e0,ez,ez_koniec, ...
    tr_z,max_dy,max_u,'VariableNames',{'Punkt','Wariant','Mp_proc', ...
    'tn_s','tr_s','eust_bez_z','eust_z_analitycznie','e_koniec_symulacji', ...
    'tr_z_s','max_odchylenie_z','max_abs_u_z'});
disp(tabela_wynikow)
fprintf('tr: pasmo 2%% wzgledem wartosci zadanej, bez zaklocenia.\n');
fprintf('tr_z: od t0 do pasma 2%% maksymalnej zmiany wywolanej zakloceniem,\n');
fprintf('      wzgledem jej koncowej wartosci. NaN oznacza zbyt krotka symulacje.\n');
fprintf('u(t) jest wejsciem obiektu PO dodaniu zaklocenia, zgodnie ze schematem.\n');

%% Wykresy do punktow 1, 2 i 3
rysujWyniki(11,'Punkt 1 - struktura otwarta',[1 3],wyniki,t0);
rysujWyniki(21,'Punkt 2 - struktura zamknieta',[2 4],wyniki,t0);
rysujWyniki(31,'Punkt 3 - Gm aperiodyczny, Kra i Krb',[5 6],wyniki,t0);
rysujWyniki(32,'Punkt 3 - Gm oscylacyjny, Kra i Krb',[7 8],wyniki,t0);

%% Rozklad biegunow - punkt 0
rysujBiegunyModeli(41,modele_mu,compose('mu = %.2g s',mu_test), ...
    'Punkt 0 - bieguny przy zmianie mu');
rysujBiegunyModeli(42,modele_xi,compose('xi = %.2g',xi_test), ...
    'Punkt 0 - bieguny przy zmianie xi');
rysujBiegunyModeli(43,modele_wn,compose('omega_n = %.2g rad/s',wn_test), ...
    'Punkt 0 - bieguny przy zmianie omega_n');

%% Rozklad biegunow - punkty 1-3
% Przy dokladnym modelu wszystkie tory r -> y odtwarzaja wybrany Gm.
% Tory z -> y sa rozne: ich transmitancje sa juz zapisane w komorce Tz.
% Zaklocenie nie zmienia biegunow ukladu; ponizej porownujemy dwa tory wejsc.
Gr = Gm(nr_Gm);
rysujBiegunyTorow(51,[1 3],Gr,Tz,opisy, ...
    'Punkt 1 - bieguny struktury otwartej');
rysujBiegunyTorow(52,[2 4],Gr,Tz,opisy, ...
    'Punkt 2 - bieguny struktury zamknietej');
rysujBiegunyTorow(53,[5 6],Gr,Tz,opisy, ...
    'Punkt 3 - bieguny, Gm aperiodyczny');
rysujBiegunyTorow(54,[7 8],Gr,Tz,opisy, ...
    'Punkt 3 - bieguny, Gm oscylacyjny');

%% Funkcje pomocnicze
function G = modelOdniesienia(mu,xi,wn,s)
    assert(mu>0 && xi>0 && wn>0,'Parametry modelu Gm musza byc dodatnie.');
    G = wn^2/((1+mu*s)*(s^2+2*xi*wn*s+wn^2));
end

function rysujModele(nr,modele,nazwy,opis)
    nowyWykres(nr);
    hold on
    czasy = cellfun(@czasUstalania,modele);
    czas = linspace(0,max(czasy)*1.3,8000);
    kolory = lines(numel(modele));
    for j = 1:numel(modele)
        [y,t] = step(modele{j},czas);
        plot(t,y,'LineWidth',1.8,'Color',kolory(j,:));
    end
    hold off
    grid on
    xlabel('Czas [s]'); ylabel('Wyjscie y(t)'); title(opis);
    legend(nazwy,'Location','best');
    jasneOsie(gcf);
end

function tr = czasUstalania(G)
    info = stepinfo(G,'SettlingTimeThreshold',0.02);
    tr = info.SettlingTime;
end

function out = symuluj(model,parametry,tkoniec,amplituda_z)
    in = Simulink.SimulationInput(model);

    pola = fieldnames(parametry);
    for j = 1:numel(pola)
        in = in.setVariable(pola{j},parametry.(pola{j}));
    end
    in = in.setVariable('z_amp',amplituda_z);

    bloki = find_system(model,'SearchDepth',1,'BlockType','Step');
    licznik = 0;

    for j = 1:numel(bloki)
        nazwa = get_param(bloki{j},'Name');

        if startsWith(nazwa,'z(') || startsWith(nazwa,'z_')
            in = in.setBlockParameter(bloki{j}, ...
                'Time',num2str(parametry.t0));
            in = in.setBlockParameter(bloki{j}, ...
                'Before','0');
            in = in.setBlockParameter(bloki{j}, ...
                'After',num2str(amplituda_z));
            licznik = licznik + 1;
        end
    end

    assert(licznik == 8, ...
        'Oczekiwano 8 blokow zaklocenia, znaleziono %d.',licznik);

    fprintf('Symulacja: amplituda zaklocenia = %.1f, bloki = %d\n', ...
        amplituda_z,licznik);

    in = in.setModelParameter('StartTime','0', ...
        'StopTime',num2str(tkoniec), ...
        'LoadInitialState','off', ...
        'ReturnWorkspaceOutputs','on', ...
        'SimulationMode','normal');

    out = sim(in);
end

function [tr_z,max_dy] = wskaznikiZaklocenia(t,dy,t0,dy_inf)
    maska = t>=t0;
    czas = t(maska)-t0;
    odpowiedz = dy(maska);
    max_dy = max(abs(odpowiedz));
    skala = max([max_dy,abs(dy_inf),1e-10]);
    ostatni = find(abs(odpowiedz-dy_inf)>0.02*skala,1,'last');
    if isempty(ostatni)
        tr_z = 0;
    elseif ostatni==numel(czas)
        tr_z = NaN;
    else
        tr_z = czas(ostatni+1);
    end
end

function rysujWyniki(nr,opis,indeksy,wyniki,t0)
    nowyWykres(nr);
    tiledlayout(numel(indeksy),2,'TileSpacing','compact','Padding','compact');
    sgtitle(opis,'Color','k');
    osie = gobjects(numel(indeksy)*2,1);
    for j = 1:numel(indeksy)
        w = wyniki(indeksy(j));
        osie(2*j-1) = nexttile;
        hold on
        p1 = plot(w.t,w.y0,'b','LineWidth',1.8);
        p2 = plot(w.t,w.yz,'r--','LineWidth',1.8);
        p3 = plot(w.t,w.ym,'k:','LineWidth',1.5);
        xline(t0,'--','z(t)','HandleVisibility','off','Color',[0.4 0.4 0.4]);
        hold off
        grid on
        title([w.opis ' - wyjscie']); xlabel('Czas [s]'); ylabel('y(t)');
        legend([p1 p2 p3],{'Bez zaklocenia','Z zakloceniem','Model Gm'},'Location','best');
        osie(2*j) = nexttile;
        hold on
        p1 = plot(w.t,w.u0,'b','LineWidth',1.8);
        p2 = plot(w.t,w.uz,'r--','LineWidth',1.8);
        xline(t0,'--','z(t)','HandleVisibility','off','Color',[0.4 0.4 0.4]);
        hold off
        grid on
        title([w.opis ' - sterowanie']); xlabel('Czas [s]'); ylabel('u(t)');
        legend([p1 p2],{'Bez zaklocenia','Z zakloceniem'},'Location','best');
    end
    linkaxes(osie,'x');
    xlim(osie(1),[0 wyniki(indeksy(1)).t(end)]);
    jasneOsie(gcf);
end

function nowyWykres(nr)
    figure(nr); clf
    set(gcf,'WindowStyle','normal','WindowState','maximized','Color','w');
end

function jasneOsie(fig)
    set(findall(fig,'Type','axes'),'Color','w','XColor','k','YColor','k','FontSize',12);
    set(findall(fig,'Type','text'),'Color','k');
    set(findall(fig,'Type','legend'),'Color','w','TextColor','k','EdgeColor','k');
end

function rysujBiegunyModeli(nr,modele,nazwy,opis)
    nowyWykres(nr);
    tiledlayout(2,3,'TileSpacing','compact','Padding','compact');
    sgtitle(opis,'Color','k');
    osie = gobjects(numel(modele),1);
    for j = 1:numel(modele)
        osie(j) = nexttile;
        mapaBiegunow(modele{j},char(nazwy(j)));
    end
    linkaxes(osie,'xy');
    wspolneGraniceBiegunow(osie,modele);
    jasneOsie(gcf);
end

function rysujBiegunyTorow(nr,indeksy,Gr,Tz,opisy,opis)
    nowyWykres(nr);
    tiledlayout(numel(indeksy),2,'TileSpacing','compact','Padding','compact');
    sgtitle(opis,'Color','k');
    osie = gobjects(2*numel(indeksy),1);
    modele = cell(1,2*numel(indeksy));
    for j = 1:numel(indeksy)
        i = indeksy(j);
        osie(2*j-1) = nexttile;
        modele{2*j-1} = Gr{i};
        mapaBiegunow(Gr{i},[opisy{i} ' | r -> y']);
        osie(2*j) = nexttile;
        modele{2*j} = Tz{i};
        mapaBiegunow(Tz{i},[opisy{i} ' | z -> y']);
    end
    linkaxes(osie,'xy');
    wspolneGraniceBiegunow(osie,modele);
    jasneOsie(gcf);
end

function mapaBiegunow(G,opis)
    p = pole(minreal(G,1e-8));
    hold on
    plot(real(p),imag(p),'bx','MarkerSize',11,'LineWidth',2);
    xline(0,'k--','LineWidth',1);
    yline(0,'k:','LineWidth',1);
    hold off
    grid on
    xlabel('Re(s) [1/s]');
    ylabel('Im(s) [1/s]');
    title(opis,'Interpreter','none');
    % Niemal identyczne bieguny sa rysowane w tym samym miejscu.
    % Grupowanie dotyczy tylko podpisow, nie zmienia transmitancji.
    tol = 1e-4*max([1;abs(p)]);
    pozostale = true(size(p));
    for j = 1:numel(p)
        if ~pozostale(j)
            continue
        end
        grupa = pozostale & abs(p-p(j))<tol;
        liczba = nnz(grupa);
        pozostale(grupa) = false;
        if liczba>1
            srodek = mean(p(grupa));
            text(real(srodek),imag(srodek),sprintf('  x%d',liczba), ...
                'VerticalAlignment','bottom','Color','b','FontSize',11);
        end
    end
end

function wspolneGraniceBiegunow(osie,modele)
    wszystkie = [];
    for j = 1:numel(modele)
        wszystkie = [wszystkie; pole(minreal(modele{j},1e-8))];
    end
    if isempty(wszystkie)
        xlim(osie(1),[-1 1]);
        ylim(osie(1),[-1 1]);
        return
    end
    lewa = min([0;real(wszystkie)]);
    prawa = max([0;real(wszystkie)]);
    szerokosc = max(prawa-lewa,0.5);
    wysokosc = max(max(abs(imag(wszystkie))),0.15*szerokosc);
    xlim(osie(1),[lewa-0.15*szerokosc,prawa+0.15*szerokosc]);
    ylim(osie(1),[-1.3*wysokosc,1.3*wysokosc]);
end
