clc; clear; close all;

%% 1. PARÁMETROS DEL MOTOR Y MODELO DISCRETO
LAA = 366e-6; J = 5e-9; RA = 55.6; B = 0; 
Ki_m = 6.49e-3; Km = 6.53e-3;

A = [ -RA/LAA, -Km/LAA, 0; Ki_m/J, -B/J, 0; 0, 1, 0 ];
Bmat = [ 1/LAA, 0; 0, -1/J; 0, 0 ];
C = eye(3); D = zeros(3,2);
sys_c = ss(A, Bmat, C, D);

Ts = 1e-4; tf = 40; t = 0:Ts:tf; N = length(t);
sys_d = c2d(sys_c, Ts, 'zoh');
Ad = sys_d.A; Bd = sys_d.B;

theta_ref = ones(1,N);
TL_amp = 1e-3; TL = zeros(1,N); TL(t >= 18 & t <= 26) = TL_amp;

%% 2. CONFIGURACIÓN DE LA INTERFAZ GRÁFICA (GUI)
% Valores iniciales conservadores
Kp_ini = 2; Ki_ini = 50; Kd_ini = 0.001;

% Crear ventana principal
fig = figure('Name', 'Sintonizacion Manual PID', 'Position', [100, 100, 900, 750], 'MenuBar', 'none');

% Crear ejes para las gráficas
ax1 = subplot(4,1,1, 'Parent', fig);
ax2 = subplot(4,1,2, 'Parent', fig);
ax3 = subplot(4,1,3, 'Parent', fig);
ax4 = subplot(4,1,4, 'Parent', fig);

% Inicializar variables vacías para guardar los "handles" de las líneas
h_theta = plot(ax1, t, zeros(1,N), 'b', 'LineWidth', 1.3); hold(ax1, 'on');
plot(ax1, t, theta_ref, 'k--', 'LineWidth', 1.2); 
grid(ax1, 'on'); ylabel(ax1, '\theta [rad]'); title(ax1, 'Ángulo');

h_wr = plot(ax2, t, zeros(1,N), 'r', 'LineWidth', 1.3);
grid(ax2, 'on'); ylabel(ax2, '\omega_r [rad/s]'); title(ax2, 'Velocidad angular');

h_ia = plot(ax3, t, zeros(1,N), 'm', 'LineWidth', 1.3);
grid(ax3, 'on'); ylabel(ax3, 'i_a [A]'); title(ax3, 'Corriente');

h_u = plot(ax4, t, zeros(1,N), 'b', 'LineWidth', 1.3); hold(ax4, 'on');
plot(ax4, t, TL, 'k--', 'LineWidth', 1.0);
grid(ax4, 'on'); xlabel(ax4, 'Tiempo [s]'); ylabel(ax4, 'u [V] / T_L'); title(ax4, 'Control y perturbación');

% Empaquetar datos necesarios para la simulación
datos.Ad = Ad; datos.Bd = Bd; datos.N = N; datos.Ts = Ts;
datos.theta_ref = theta_ref; datos.TL = TL;
datos.h_theta = h_theta; datos.h_wr = h_wr; datos.h_ia = h_ia; datos.h_u = h_u;
datos.ax1 = ax1; % Para actualizar el título

%% 3. CREACIÓN DE SLIDERS Y TEXTOS
% Posiciones en la ventana [izquierda, abajo, ancho, alto]
% Slider Kp
txt_Kp = uicontrol('Style', 'text', 'Position', [50, 60, 120, 20], 'String', sprintf('Kp = %.3f', Kp_ini), 'FontSize', 10);
sl_Kp  = uicontrol('Style', 'slider', 'Min', 0, 'Max', 20, 'Value', Kp_ini, 'Position', [50, 40, 200, 20]);

% Slider Ki
txt_Ki = uicontrol('Style', 'text', 'Position', [300, 60, 120, 20], 'String', sprintf('Ki = %.1f', Ki_ini), 'FontSize', 10);
sl_Ki  = uicontrol('Style', 'slider', 'Min', 0, 'Max', 500, 'Value', Ki_ini, 'Position', [300, 40, 200, 20]);

% Slider Kd
txt_Kd = uicontrol('Style', 'text', 'Position', [550, 60, 120, 20], 'String', sprintf('Kd = %.5f', Kd_ini), 'FontSize', 10);
sl_Kd  = uicontrol('Style', 'slider', 'Min', 0, 'Max', 0.01, 'Value', Kd_ini, 'Position', [550, 40, 200, 20]);

%% 4. ASIGNAR CALLBACKS A LOS SLIDERS
% Cuando muevas un slider, se llama a la función "actualizar_simulacion"
cb_func = @(src, event) actualizar_simulacion(sl_Kp, sl_Ki, sl_Kd, txt_Kp, txt_Ki, txt_Kd, datos);
set(sl_Kp, 'Callback', cb_func);
set(sl_Ki, 'Callback', cb_func);
set(sl_Kd, 'Callback', cb_func);

% Ejecutar una vez para inicializar las gráficas
actualizar_simulacion(sl_Kp, sl_Ki, sl_Kd, txt_Kp, txt_Ki, txt_Kd, datos);

%% 5. FUNCIÓN DE SIMULACIÓN Y ACTUALIZACIÓN
% (Debe ir al final del script)
function actualizar_simulacion(sl_Kp, sl_Ki, sl_Kd, txt_Kp, txt_Ki, txt_Kd, d)
    % Leer valores de los sliders
    Kp = get(sl_Kp, 'Value');
    Ki = get(sl_Ki, 'Value');
    Kd = get(sl_Kd, 'Value');
    
    % Actualizar textos en la interfaz
    set(txt_Kp, 'String', sprintf('Kp = %.3f', Kp));
    set(txt_Ki, 'String', sprintf('Ki = %.1f', Ki));
    set(txt_Kd, 'String', sprintf('Kd = %.5f', Kd));
    
    % Actualizar título del primer gráfico
    title(d.ax1, sprintf('Ángulo (Kp=%.2f, Ki=%.1f, Kd=%.4e)', Kp, Ki, Kd));

    % Calcular constantes incrementales
    A0 = (2*Kp + Ki*d.Ts + 2*Kd/d.Ts)/2;
    B0 = (-2*Kp + Ki*d.Ts - 4*Kd/d.Ts)/2;
    C0 = Kd/d.Ts;
    
    % Inicializar simulación
    u_max = 12; u_min = -12;
    x = zeros(3, d.N); u = zeros(1, d.N); e = zeros(1, d.N);
    x(:,1) = [0;0;0];
    e(1) = d.theta_ref(1) - x(3,1); e(2) = d.theta_ref(2) - x(3,1);
    
    % Lazo de control
    for k = 3:d.N-1
        e(k) = d.theta_ref(k) - x(3,k);
        u(k) = u(k-1) + A0*e(k) + B0*e(k-1) + C0*e(k-2);
        u(k) = min(max(u(k), u_min), u_max);
        inp = [u(k); d.TL(k)];
        x(:,k+1) = d.Ad*x(:,k) + d.Bd*inp;
    end
    
    % Extraer datos
    ia = x(1,:); wr = x(2,:); theta = x(3,:);
    
    % Actualizar las líneas de las gráficas sin redibujar todo (más rápido)
    set(d.h_theta, 'YData', theta);
    set(d.h_wr, 'YData', wr);
    set(d.h_ia, 'YData', ia);
    set(d.h_u, 'YData', u);
    
    drawnow; % Forzar a MATLAB a dibujar los cambios instantáneamente
end