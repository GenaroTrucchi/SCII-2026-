clc; clear; close all;

%% CARGA DE DATOS
% Se importan los datos medidos del motor desde el archivo externo
Datos = readmatrix('Curvas_Medidas_Motor_2026');
t = Datos(:,1);   % Tiempo
Wm = Datos(:,2);  % Velocidad angular
I = Datos(:,3);   % Corriente
Va = Datos(:,4);  % Tensión de armadura
TL = Datos(:,5);  % Torque de carga (perturbación)
dt = mean(diff(t)); % Paso de tiempo promedio

%% PREPROCESAMIENTO (SUAVIZADO)
% Aplicación de filtro para reducir el ruido en las señales medidas
Wm_f = smoothdata(Wm, 'sgolay', 21); % Velocidad angular suavizada
I_f = smoothdata(I , 'sgolay', 21);  % Corriente suavizada

%% DETECCIÓN DEL EVENTO (ESCALÓN)
% Se busca el momento exacto en que se aplica el escalón de tensión
dVa = diff(Va);
idxStep = find(dVa > 0.5*max(dVa), 1, 'first') + 1;

if isempty(idxStep)
    error('No se pudo detectar el escalon de tension.');
end

delayT = t(idxStep); % Tiempo de inicio del escalón
Ei = max(Va);        % Magnitud del escalón aplicado
fprintf('Escalon detectado en t0 = %.4f s\n', delayT);
fprintf('Amplitud del escalon Ei = %.4f V\n', Ei);

%% CONFIGURACIÓN DE VENTANA DE IDENTIFICACIÓN
% Definición del intervalo de tiempo para el análisis de Chen
t_ini = delayT;
t_fin = min(delayT + 8, t(end));
idxWin = (t >= t_ini) & (t <= t_fin);
t_id = t(idxWin);
W_id = Wm_f(idxWin);
I_id = I_f(idxWin);
Va_id = Va(idxWin);

%% CÁLCULO DE CONDICIONES INICIALES Y GANANCIAS
% Cálculo de valores iniciales y finales para obtener las ganancias estáticas (K)
W0 = mean(Wm_f(max(1,idxStep-20):idxStep-1));
I0 = mean(I_f(max(1,idxStep-20):idxStep-1));
idxEnd = find(idxWin, 1, 'last');
Wf = mean(Wm_f(max(1,idxEnd-20):idxEnd));
If = mean(I_f(max(1,idxEnd-20):idxEnd));

K_W = (Wf - W0)/Ei;
K_I = (If - I0)/Ei;

fprintf('\n===== GANANCIAS =====\n');
fprintf('K_W = %.8f (rad/s)/V\n', K_W);
fprintf('K_I = %.8f A/V\n', K_I);

%% PROCESO DE IDENTIFICACIÓN (PUNTOS CHEN)
% Búsqueda iterativa de los mejores 3 puntos para el método de Chen
fprintf('\nBuscando puntos Chen para velocidad...\n');
resW = buscarPuntosChenCasiEqui( ...
    t, Wm_f, W0, Ei, K_W, delayT, t_ini, t_fin, Va, ...
    delayT + 0.6, delayT + 4.0, 0.05, 0.15);

fprintf('Buscando puntos Chen para corriente...\n');
resI = buscarPuntosChenCasiEqui( ...
    t, I_f, I0, Ei, K_I, delayT, t_ini, t_fin, Va, ...
    delayT + 0.4, delayT + 3.5, 0.05, 0.15);

%% PRESENTACIÓN DE RESULTADOS DE CHEN
% Mostrar parámetros intermedios y finales para la velocidad
fprintf('\n===== VELOCIDAD =====\n');
fprintf('Puntos abs = [%.4f %.4f %.4f] s\n', resW.tpts_abs);
fprintf('Puntos loc = [%.4f %.4f %.4f] s\n', resW.tpts_abs - delayT);
fprintf('k1 = %.10f\n', resW.k1);
fprintf('k2 = %.10f\n', resW.k2);
fprintf('k3 = %.10f\n', resW.k3);
fprintf('be = %.12e\n', resW.be);
fprintf('alfa1 = %.10f\n', resW.alfa1);
fprintf('alfa2 = %.10f\n', resW.alfa2);
fprintf('T1 = %.8f s\n', resW.T1);
fprintf('T2 = %.8f s\n', resW.T2);
fprintf('T3 = %.8f s\n', resW.T3);
fprintf('NRMSE = %.8f\n', resW.nrmse);

% Mostrar parámetros intermedios y finales para la corriente
fprintf('\n===== CORRIENTE =====\n');
fprintf('Puntos abs = [%.4f %.4f %.4f] s\n', resI.tpts_abs);
fprintf('Puntos loc = [%.4f %.4f %.4f] s\n', resI.tpts_abs - delayT);
fprintf('k1 = %.10f\n', resI.k1);
fprintf('k2 = %.10f\n', resI.k2);
fprintf('k3 = %.10f\n', resI.k3);
fprintf('be = %.12e\n', resI.be);
fprintf('alfa1 = %.10f\n', resI.alfa1);
fprintf('alfa2 = %.10f\n', resI.alfa2);
fprintf('T1 = %.8f s\n', resI.T1);
fprintf('T2 = %.8f s\n', resI.T2);
fprintf('T3 = %.8f s\n', resI.T3);
fprintf('NRMSE = %.8f\n', resI.nrmse);

% Asignación de Funciones de Transferencia (FT)
G_W = resW.G;
G_I = resI.G;

disp(' ');
disp('===== FT VELOCIDAD / TENSION =====');
G_W
disp(' ');
disp('===== FT CORRIENTE / TENSION =====');
G_I

%% VALIDACIÓN DE LAS FT IDENTIFICADAS
% Se reconstruye la respuesta del sistema usando las FT (sin considerar TL aún)
t_sim = t - t(1);
W_obt = lsim(G_W, Va, t_sim) + W0;
I_obt = lsim(G_I, Va, t_sim) + I0;

rmse_W = sqrt(mean((W_obt(idxWin) - Wm(idxWin)).^2));
rmse_I = sqrt(mean((I_obt(idxWin) - I(idxWin)).^2));

fprintf('\n===== ERRORES DE VALIDACION FT =====\n');
fprintf('RMSE velocidad = %.8f\n', rmse_W);
fprintf('RMSE corriente = %.8f\n', rmse_I);

%% CÁLCULO DE PARÁMETROS FÍSICOS DEL MOTOR
% Descomposición de las FT para hallar J, B, L, R, Ki y Km
[numW, denW] = tfdata(G_W, 'v');
[numI, denI] = tfdata(G_I, 'v');

% Normalización respecto al término de mayor orden del denominador
numW = numW / denW(end);
denW = denW / denW(end);
numI = numI / denI(end);
denI = denI / denI(end);

% Limpieza de coeficientes despreciables
tol = 1e-12;
idxNW = find(abs(numW) > tol, 1, 'first');
idxNI = find(abs(numI) > tol, 1, 'first');
numW = numW(idxNW:end);
numI = numI(idxNI:end);

fprintf('\n===== POLINOMIOS NORMALIZADOS =====\n');
disp('numW = '); disp(numW);
disp('denW = '); disp(denW);
disp('numI = '); disp(numI);
disp('denI = '); disp(denI);

% Validación de orden del sistema
if length(numW) ~= 2
    error('El numerador de G_W no quedo de orden 1.');
end
if length(numI) ~= 2
    error('El numerador de G_I no quedo de orden 1.');
end

% Despeje de constantes físicas a partir de los coeficientes normalizados
Ki = numW(2);
J = numI(1);
B = numI(2);
A2 = denI(1); % L*J
A1 = denI(2); % R*J + L*B
A0 = denI(3); % R*B + Ki*Km
L = A2 / J;
R = (A1 - L*B) / J;
Km = (A0 - R*B) / Ki;

fprintf('\n===== PARAMETROS IDENTIFICADOS =====\n');
fprintf('Ki = %.8f\n', Ki);
fprintf('J = %.8f\n', J);
fprintf('B = %.8f\n', B);
fprintf('L = %.8f\n', L);
fprintf('R = %.8f\n', R);
fprintf('Km = %.8f\n', Km);

%% AJUSTE FINO Y SIMULACIÓN CON PERTURBACIÓN
% Aplicación de ajustes manuales y torque de carga
gamma_TL = 0.925;
B_adj = 0.295;
Km_adj = Km;
TL_sim = gamma_TL * TL;

fprintf('\n===== AJUSTE FINO USADO =====\n');
fprintf('gamma_TL = %.4f\n', gamma_TL);
fprintf('B_adj = %.8f\n', B_adj);
fprintf('Km_adj = %.8f\n', Km_adj);

% Simulación completa integrando las ecuaciones diferenciales del motor
N = length(t);
ia_sim = zeros(N,1);
wr_sim = zeros(N,1);
ia_sim(1) = I0;
wr_sim(1) = W0;

for k = 1:N-1
    dia = -(R/L)*ia_sim(k) - (Km_adj/L)*wr_sim(k) + (1/L)*Va(k);
    dwr = (Ki/J)*ia_sim(k) - (B_adj/J)*wr_sim(k) - (1/J)*TL_sim(k);
    ia_sim(k+1) = ia_sim(k) + dt*dia;
    wr_sim(k+1) = wr_sim(k) + dt*dwr;
end

% Cálculo de error final
rmse_W_full = sqrt(mean((wr_sim - Wm).^2));
rmse_I_full = sqrt(mean((ia_sim - I ).^2));

fprintf('\n===== ERRORES MODELO COMPLETO CON TL =====\n');
fprintf('RMSE velocidad = %.8f\n', rmse_W_full);
fprintf('RMSE corriente = %.8f\n', rmse_I_full);

%% GRÁFICAS FINALES
% Figura 1: Respuesta temporal completa
figure(1);
subplot(3,1,1)
plot(t, Wm, 'r', 'LineWidth', 1.3); hold on;
plot(t, wr_sim, 'b--', 'LineWidth', 1.3);
grid on; ylabel('[rad/s]'); xlabel('[s]');
title('Velocidad Angular');
legend('Medida','Modelo con perturbacion','Location','best');

subplot(3,1,2)
plot(t, I, 'r', 'LineWidth', 1.3); hold on;
plot(t, ia_sim, 'b--', 'LineWidth', 1.3);
grid on; ylabel('[A]'); xlabel('[s]');
title('Corriente');
legend('Medida','Modelo con perturbacion','Location','best');

subplot(3,1,3)
plot(t, Va, 'k', 'LineWidth', 1.3); hold on;
plot(t, TL, 'm', 'LineWidth', 1.3);
grid on; ylabel('[V] / TL'); xlabel('[s]');
title('Tension y perturbacion');
legend('Va','TL','Location','best');

% Figura 2: Visualización de los puntos elegidos por el algoritmo de Chen
figure(2);
subplot(2,1,1)
plot(t_id, W_id, 'b', 'LineWidth', 1.5); hold on;
plot(resW.tpts_abs, interp1(t, Wm_f, resW.tpts_abs, 'linear'), ...
    'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
grid on; ylabel('[rad/s]'); xlabel('[s]');
title('Velocidad angular con puntos Chen');

subplot(2,1,2)
plot(t_id, I_id, 'Color', [0.93 0.55 0.13], 'LineWidth', 1.5); hold on;
plot(resI.tpts_abs, interp1(t, I_f, resI.tpts_abs, 'linear'), ...
    'ro', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
grid on; ylabel('[A]'); xlabel('[s]');
title('Corriente con puntos Chen');

% Figura 3: Comparación directa entre FT identificada y mediciones
figure(3);
subplot(2,1,1)
plot(t, Wm, 'r', 'LineWidth', 1.3); hold on;
plot(t, W_obt, 'b--', 'LineWidth', 1.3);
grid on; ylabel('[rad/s]'); xlabel('[s]');
title('Velocidad angular: FT identificada');
legend('Medida','Reconstruida por FT','Location','best');

subplot(2,1,2)
plot(t, I, 'r', 'LineWidth', 1.3); hold on;
plot(t, I_obt, 'b--', 'LineWidth', 1.3);
grid on; ylabel('[A]'); xlabel('[s]');
title('Corriente: FT identificada');
legend('Medida','Reconstruida por FT','Location','best');

%% FUNCIONES PARA LA IDENTIFICACIÓN
function res = buscarPuntosChenCasiEqui(t, y, y0, Ei, K, delayT, t_ini, t_fin, u, tmin, tmax, paso, tolerancia)
    % Genera un vector de candidatos temporales
    tc = tmin:paso:tmax;
    mejor.ok = false;
    mejor.nrmse = inf;
    
    % Triple lazo para probar todas las combinaciones de 3 puntos
    for i = 1:numel(tc)-2
        for j = i+1:numel(tc)-1
            for k = j+1:numel(tc)
                tpts_abs = [tc(i), tc(j), tc(k)];
                
                % Verificación de límites
                if tpts_abs(1) < t_ini || tpts_abs(3) > t_fin
                    continue;
                end
                
                % Verificación de cuasi-equidistancia temporal
                d1 = tpts_abs(2) - tpts_abs(1);
                d2 = tpts_abs(3) - tpts_abs(2);
                if abs(d1 - d2) > tolerancia
                    continue;
                end
                
                % Cálculo de la FT con la terna actual
                try
                    tmp = chenConTriple(t, y, y0, Ei, K, tpts_abs, delayT, t_ini, t_fin, u);
                    if isfinite(tmp.nrmse) && tmp.nrmse < mejor.nrmse
                        mejor = tmp;
                        mejor.ok = true;
                    end
                catch
                end
            end
        end
    end
    
    if ~mejor.ok
        error('No se encontro una terna valida casi equidistante.');
    end
    res = mejor;
end

function res = chenConTriple(t, y, y0, Ei, K, tpts_abs, delayT, t_ini, t_fin, u)
    % Interpolación de valores en los puntos seleccionados
    y1 = interp1(t, y, tpts_abs(1), 'linear') - y0;
    y2 = interp1(t, y, tpts_abs(2), 'linear') - y0;
    y3 = interp1(t, y, tpts_abs(3), 'linear') - y0;
    
    % Cálculo de parámetros k de Chen
    k1 = y1/(Ei*K) - 1;
    k2 = y2/(Ei*K) - 1;
    k3 = y3/(Ei*K) - 1;
    
    % Discriminante de la ecuación de segundo orden
    be = 4*k1^3*k3 - 3*k1^2*k2^2 - 4*k2^3 + k3^2 + 6*k1*k2*k3;
    den = 2*(k1^2 + k2);
    
    if be <= 0 || abs(den) < 1e-12
        error('be invalido');
    end
    
    % Raíces alfa para el cálculo de constantes de tiempo
    alfa1 = (k1*k2 + k3 - sqrt(be)) / den;
    alfa2 = (k1*k2 + k3 + sqrt(be)) / den;
    
    % Validación de estabilidad y realidad
    if ~(isreal(alfa1) && isreal(alfa2) && alfa1 > 0 && alfa1 < 1 && alfa2 > 0 && alfa2 < 1)
        error('alfa invalido');
    end
    
    beta = (k1 + alfa2) / (alfa1 - alfa2);
    dt_ref = tpts_abs(2) - tpts_abs(1);
    
    % Constantes de tiempo T1, T2 y cero T3
    T1 = -dt_ref / log(alfa1);
    T2 = -dt_ref / log(alfa2);
    T3 = beta*(T1 - T2) + T1;
    
    % Creación del objeto Transfer Function
    s = tf('s');
    G = K * (T3*s + 1) / ((T1*s + 1)*(T2*s + 1));
    
    % Cálculo de error de ajuste para la terna actual
    idxVal = (t >= t_ini) & (t <= t_fin);
    tVal = t(idxVal);
    yhat = lsim(G, u(idxVal), tVal - tVal(1)) + y0;
    yref = y(idxVal);
    
    rmse = sqrt(mean((yhat - yref).^2));
    nrmse = rmse / max(max(yref)-min(yref), eps);
    
    % Empaquetado de resultados
    res.tpts_abs = tpts_abs;
    res.k1 = k1; res.k2 = k2; res.k3 = k3;
    res.be = be; res.alfa1 = alfa1; res.alfa2 = alfa2;
    res.T1 = T1; res.T2 = T2; res.T3 = T3;
    res.beta = beta; res.G = G;
    res.rmse = rmse; res.nrmse = nrmse;
end