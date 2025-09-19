function [T_5,h_5,M,W_sh] = fun_esp_iso_st(p_5,N,p_4,h_4,A_leak,A_su,T_loss,V_s_exp,rv,eta_iso_es)

global fluido

% caduta di pressione all'alimentazione (su-su,1)

%h_4 = py.CoolProp.CoolProp.PropsSI('H','T',T_4,'P',p_4,fluido); % entalpia specifica al punto 4 [J/kg]
h_su = h_4; % entalpia all'alimentazione [J/kg]
s_su = py.CoolProp.CoolProp.PropsSI('S','P',p_4,'H',h_su,fluido); % entropia all'alimentazione [J/kg/K]

cp_su = py.CoolProp.CoolProp.PropsSI('C','H',h_su,'P',p_4,fluido); % calore specifico nella sezione su [J/kg/K]
R_su_un = py.CoolProp.CoolProp.PropsSI('GAS_CONSTANT','H',h_su,'P',p_4,fluido); % costante universale dei gas [J/mol/K]
massa_molare_su = py.CoolProp.CoolProp.PropsSI('M','H',h_su,'P',p_4,fluido); % massa molare [kg/mol]
    
R_su = R_su_un/massa_molare_su; % costante specifica del gas [J/kg/K]

gamma_su = cp_su/(cp_su - R_su); % esponente isoentropico [dim]

p_crit = p_4*((2/(gamma_su + 1))^(gamma_su/(gamma_su - 1))); % pressione critica [Pa]

% definizione dati iniziali per ciclo iterativo

p_su_1 = p_4; % pressione nella sezione su,1 di primo tentativo [Pa]
delta_p = 100;

while delta_p >= 1

h_su_1 = h_su; % MODIFICA RISPETTO A MODELLO LEMORT, CONSIDERIAMO IL RECUPERO DI ENERGIA CINETICA
% h_su_1 = py.CoolProp.CoolProp.PropsSI('H','S',s_su,'P',p_su_1,fluido); % entalpia specifica nella sezione su,1 [J/kg]
%s_su_1 = py.CoolProp.CoolProp.PropsSI('S','S',s_su,'P',p_su_1,fluido); % entropia specifica nella sezione su,1 [J/kg/K]
v_su_1 = 1/(py.CoolProp.CoolProp.PropsSI('D','S',s_su,'P',p_su_1,fluido)); % volume specifico nella sezione su,1 [m^3/kg]

% perdite interne

h_su_2 = h_su_1; % entalpia specifica nella sezione su,2 [J/kg]
s_su_2 = s_su; % entropia specifica nella sezione su,2 [J/kg/K]
v_su_2 = v_su_1; % volume specifico nella sezione su,2 [m^3/kg]
p_su_2 = p_su_1; % pressione nella sezione su,2 [Pa]
    
cp_su_2_zero = py.CoolProp.CoolProp.PropsSI('C','H',h_su_2,'P',p_su_2,fluido); % calore specifico nella sezione su,2 [J/kg/K]
R_su_2_un = py.CoolProp.CoolProp.PropsSI('GAS_CONSTANT','H',h_su_2,'P',p_su_2,fluido); % costante universale dei gas [J/mol/K]
massa_molare_zero = py.CoolProp.CoolProp.PropsSI('M','H',h_su_2,'P',p_su_2,fluido); % massa molare [kg/mol]    

R_su_2_init = R_su_2_un/massa_molare_zero; % costante specifica del gas [J/kg/K]

gamma_su_2_init = cp_su_2_zero/(cp_su_2_zero - R_su_2_init); % esponente isoentropico [dim]

p_ex_2 = p_5; % pressione nella sezione ex,2 [Pa]
p_crit_leak = p_su_2*((2/(gamma_su_2_init + 1))^(gamma_su_2_init/(gamma_su_2_init - 1))); % pressione critica [Pa]
p_thr_leak = max(p_ex_2, p_crit_leak); % pressione nella sezione di gola [Pa]

v_thr_leak = 1/(py.CoolProp.CoolProp.PropsSI('D','P',p_thr_leak,'S',s_su_2,fluido)); % volume specifico nella sezione di gola [m^3/kg]
h_thr_leak = py.CoolProp.CoolProp.PropsSI('H','P',p_thr_leak,'S',s_su_2,fluido); % entalpia specifica nella sezione di gola [J/kg]

M_leak = A_leak/v_thr_leak*sqrt(2*(h_su_2 - h_thr_leak)); % portata persa [kg/s]

M_in = (N*V_s_exp)/(60*v_su_2); % portata interna [kg/s]

M = M_in + M_leak; % portata totale [kg/s]

p_zero = p_4;
fun_1 = @(p_thr_su) abs(M - A_su*py.CoolProp.CoolProp.PropsSI('D','S',s_su,'P',p_thr_su,fluido)*sqrt(2*(h_su - py.CoolProp.CoolProp.PropsSI('H','S',s_su,'P',p_thr_su,fluido))));
options = optimoptions('fmincon','display','none');
p_thr_su = fmincon(fun_1,p_zero,[],[],[],[],0,p_4,[],options); % pressione nella sezione di gola [Pa]

% calcolo del delta e aggiornamento variabile
p_su_1_e = max(p_thr_su, p_crit); % pressione effettiva nella sezione su,1 [Pa]
delta_p = abs(p_su_1_e - p_su_1);
p_su_1 = p_su_1_e;
end

% Inizio Analisi Multi-Stadio 
n_stadi = 1:10;
h_ris = zeros(size(n_stadi));
W_ris = zeros(size(n_stadi));
T_ris = zeros(size(n_stadi));

% potenza erogata (su,2-ex,2)
for idx = 1:length(n_stadi)
    n = n_stadi(idx);

    % Inizializzazione delle condizioni di partenza per l'espansione a 'n' stadi
    p_stadio = p_su_2;
    h_stadio = h_su_2;
    v_stadio = v_su_2;
    s_stadio = s_su_2;

     % Calcolo del rapporto volumetrico per ogni stadio
    rv_stadio = rv^(1/n);
    
    % Ciclo interno: esegue l'espansione per ogni stadio da 1 a 'n'
    for i = 1:n
        % Aggiornamento delle proprietà del fluido all'inizio dello stadio corrente
        cp_curr = py.CoolProp.CoolProp.PropsSI('C','H',h_stadio,'P',p_stadio,fluido);
        massa_molare = py.CoolProp.CoolProp.PropsSI('M','H',h_stadio,'P',p_stadio,fluido);
        R_curr = R_su_2_un / massa_molare;
        gamma_curr = cp_curr / (cp_curr - R_curr);

        % Calcolo dello stato a fine stadio
        p_next_is = p_stadio * (1/rv_stadio)^gamma_curr;
        h_next_is = py.CoolProp.CoolProp.PropsSI('H','P',p_next_is,'S',s_stadio,fluido);
        h_next = h_stadio - (h_stadio - h_next_is) * eta_iso_es;
        v_next = v_stadio * rv_stadio;
        d_next = 1 / v_next;
        p_next = py.CoolProp.CoolProp.PropsSI('P','D',d_next,'H',h_next,fluido);
        s_next = py.CoolProp.CoolProp.PropsSI('S','D',d_next,'H',h_next,fluido);

        % Aggiornamento dello stato per lo stadio successivo
        p_stadio = p_next;
        v_stadio = v_next;
        h_stadio = h_next;
        s_stadio = s_next;
    end

    % Alla fine del ciclo interno, 'h_sc' è l'entalpia finale 'h_ad'
    p_ad = p_stadio;
    v_ad = v_stadio;
    h_ad = h_stadio;

     % Calcolo delle prestazioni complessive per 'n' stadi
    W_in = M_in*((h_su_2 - h_ad) + v_ad*(p_ad - p_ex_2));
    W_loss = 2*pi*N*T_loss/60;
    W_sh = W_in - W_loss;
    
    h_ex_2 = h_su_2 - W_in/M_in;
    h_ex_1 = (h_su_2*M_leak + h_ex_2*M_in)/M;
    
    h_5 = h_ex_1;
    T_5 = py.CoolProp.CoolProp.PropsSI('T','P',p_5,'H',h_5,fluido);
    
    % Risultati per il grafico
    h_ris(idx) = h_5;
    W_ris(idx) = W_sh;
    T_ris(idx) = T_5;
end
end
