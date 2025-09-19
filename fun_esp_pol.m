function [T_5,M,W_sh] = fun_esp_copia(p_5,N,p_4,T_4,A_leak,A_su,T_loss,V_s_exp,rv,eta_pol)

global fluido

% caduta di pressione all'alimentazione (su-su,1)

h_4 = py.CoolProp.CoolProp.PropsSI('H','T',T_4,'P',p_4,fluido); % entalpia specifica al punto 4 [J/kg]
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
    
cp_su_2 = py.CoolProp.CoolProp.PropsSI('C','H',h_su_2,'P',p_su_2,fluido); % calore specifico nella sezione su,2 [J/kg/K]
R_su_2_un = py.CoolProp.CoolProp.PropsSI('GAS_CONSTANT','H',h_su_2,'P',p_su_2,fluido); % costante universale dei gas [J/mol/K]
massa_molare = py.CoolProp.CoolProp.PropsSI('M','H',h_su_2,'P',p_su_2,fluido); % massa molare [kg/mol]
    
R_su_2 = R_su_2_un/massa_molare; % costante specifica del gas [J/kg/K]

gamma_su_2 = cp_su_2/(cp_su_2 - R_su_2); % esponente isoentropico [dim]

p_ex_2 = p_5; % pressione nella sezione ex,2 [Pa]
p_crit_leak = p_su_2*((2/(gamma_su_2 + 1))^(gamma_su_2/(gamma_su_2 - 1))); % pressione critica [Pa]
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

% potenza erogata (su,2-ex,2)
m = gamma_su_2 / (gamma_su_2 - eta_pol * (gamma_su_2 - 1)); % esponente della politropica    
p_ad = p_su_2*(1/rv)^m; % pressione nella sezione ad [Pa]
v_ad = v_su_2*rv; % volume specifico nella sezione ad [m^3/kg]
d_ad = 1 / v_ad; % densità sezione ad [kg/m^3]
h_ad = py.CoolProp.CoolProp.PropsSI('H','P',p_ad,'D',d_ad,fluido); % entalpia specifica nella sezione ad [J/kg]


W_in = M_in*((h_su_2 - h_ad) + v_ad*(p_ad - p_ex_2)); % potenza interna [W]
W_loss = 2*pi*N*T_loss/60; % potenza meccanica persa [W]

W_sh = W_in - W_loss; % potenza meccanica all'albero [W]

% mescolamento adiabatico (ex,2-ex,1)
    
h_ex_2 = h_su_2 - W_in/M_in; % entalpia specifica nella sezione ex,2 [J/kg]
h_ex_1 = (h_su_2*M_leak + h_ex_2*M_in)/M; % entalpia specifica nella sezione ex,1 [J/kg]

% scarico (ex,1-ex)

h_5 = h_ex_1; % entalpia specifica al punto 5 [J/kg]
    
T_5 = py.CoolProp.CoolProp.PropsSI('T','H',h_5,'P',p_5,fluido); % temperatura al punto 5 [K]

% calcolo del rendimento

%h_5_is = py.CoolProp.CoolProp.PropsSI('H','S',s_su,'P',p_5,fluido); % entalpia specifica al punto 5 ideale [J/kg]

%eta_is = W_sh/(M*(h_4 - h_5_is)); % rendimento isoentropico globale

end