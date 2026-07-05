% Add to path
addpath('Classes');
addpath('Conversions');

clear; 
clc; 
close all;

%% Inputs da planta
sDrone.l = 0.3;            % Comprimento do braço [m]
sDrone.delta = pi/2;       % Ângulo dos rotores frontais [rad]
sDrone.k_f = 2.5e-5;       % Coeficiente de força/empuxo [N/(rad/s)^2]
sDrone.k = 0.02;           % Razão torque/empuxo (k_tau/k_f) [Nm/N]
sDrone.mu_m = 0.01;        % Constante de tempo do motor (\mu_m)
sDrone.k_m = 1000;         % Ganho do motor
sDrone.m = 0.5;            % Massa [kg]
sDrone.g = 9.81;           % Gravidade [m/s^2]
sDrone.J = 0.01 * eye(3);  % Matriz de Inércia [kg.m^2] 

%% Parâmetros de simulação
Ts    = 0.01;        % Período de amostragem [s] 
Tend  = 20;           % Tempo de simulação [s]

%% Inputs do controlador          

% MELHOR (quadprog)
% sControl.K1 = diag([0.80, 0.80, 0.80, 0.80, 0.80, 0.80]);     % Ganho proporcional
% sControl.K2 = diag([2.5, 2.5, 2.5, 2.5, 2.5, 2.5]);     % Ganho derivativo

% % MELHOR (pseudo inversa)
sControl.K1 = diag([0.2, 0.2, 0.2, 0.2, 0.2, 0.2]);     % Ganho proporcional
sControl.K2 = diag([95, 95, 95, 95, 95, 95]);     % Ganho derivativo


sControl.m = 0.5;
sControl.l = 0.3; 
sControl.delta = pi/2; 
sControl.k_f = 2.5e-5;         % Coeficiente de força/empuxo [N/(rad/s)^2]
sControl.k = 0.02;           % Razão torque/empuxo (k_tau/k_f) [Nm/N]
sControl.mu_m = 0.01;        % Constante de tempo do motor (\mu_m)
sControl.k_m = 1000;
sControl.J = 0.01 * eye(3);  % Matriz de Inércia [kg.m^2] 
sControl.g = 9.81;           % Gravidade [m/s^2]
sControl.tau_max = [0.1; 0.1; 0.1]; % Adicionado limite de torque padrão

%% Inputs do Guidance
% Definição dos alvos das 3 fases [X; Y; Z]
sGuidance.wp_decolagem = [0; 0; 4];   % Sobe reto até 4 metros
sGuidance.wp_cruzeiro  = [10; 10; 4];   % Voa até a coordenada (10, 10) mantendo a altura
sGuidance.wp_pouso     = [10; 10; 0];   % Desce reto até o chão

% Yaws desejados para cada fase [Decolagem, Cruzeiro, Pouso]
sGuidance.yaws = [deg2rad(0), deg2rad(0), deg2rad(0)];

% Quanto tempo o drone terá para realizar CADA fase independentemente
sGuidance.duracoes = [5, 10, 5]; % 5s para subir, 10s para navegar, 5s para pousar (Total: 20s)

%% Instanciação dos objetos
oDrone = cMav(sDrone);
oControl = cControl(sControl);
oGuidance = cGuidance(sGuidance);

% Preparação dos vetores de simulação
N = round(Tend / Ts);   
t = (0:N-1) * Ts;         

% Arrays de Log
R     = zeros(3, N);
R_    = zeros(3, N);
F_log = zeros(3, N);
TAU   = zeros(3, N);
ETA   = zeros(6, N);
EUL   = zeros(3, N);
EUL_  = zeros(3, N);
FG_   = zeros(3, N);

V        = zeros(3, N); % Log de velocidade linear
W        = zeros(3, N); % Log de velocidade angular
ALFA_LOG = zeros(3, N); % Log do comando de atitude

f     = 0.1; 
omg = 2 * pi * f;

% Laço principal de simulação
disp('Iniciando simulação...');
tic;

for k = 1:N
    tk = t(k);
   
    % %%%%%%%%%%%%%%%%%%%%%%%%% GUIDANCE %%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % BLOCO DE GUIAGEM ULTRA SUAVE (GRAU 9)

    % 1. Atualiza o relógio interno e gerencia as transições de fase
    oGuidance = oGuidance.updateTime(Ts);

    % 2. Computa o lambda de grau 9 e gera as referências espaciais
    oGuidance = oGuidance.getDesiredState();

    % 3. Extrai as variáveis para alimentar o controlador
    r_ = oGuidance.r_d;
    D_ = oGuidance.D_d;

    % Converte a matriz SO(3) para ângulos de Euler para o seu bloco CAP
    [x_, y_, z_] = dcm2angle(D_, 'XYZ');
    alfa_ = [x_; y_; z_];

    % Derivação limpa da velocidade sem picos bruscos
    if k == 1
        v_ = [0; 0; 0];
    else
        v_ = (r_ - R_(:, k-1)) / Ts;
    end
    a_ = [0; 0; 0];
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
   
    %Alimentação do controle de posição e atitude (CAP)
    oControl.r_ = r_;
    oControl.v_ = v_;
    oControl.a_ = a_;
    oControl.alfa_ = alfa_;
    
    % Realimentação de estados (Planta -> Controlador)
    oControl.r = oDrone.r;
    oControl.v = oDrone.v;
    oControl.w = oDrone.w;
    oControl.q = oDrone.q;
    
    % Malha de controle (Dinâmica inversa)
    oControl = oControl.CAP(); % Controle de atitude
    %oControl = oControl.AC(); % Alocação de controle
    oControl = oControl.pseudoinverse();
   
    % Atualização de comando dos rotores (Controlador -> Planta)
    oDrone.eta = oControl.eta;
    
    % Planta
    oDrone = oDrone.propeller();
    oDrone = oDrone.efforts();
    oDrone = oDrone.dynamics();

    % Armazenamento de dados para os gráficos
    R(:, k)     = oDrone.r;
    R_(:, k)    = r_;
    F_log(:, k) = oControl.f_;
    TAU(:, k)   = oControl.taub_;
    ETA(:, k)   = oDrone.eta;
    n   = quat2eul(oDrone.q','XYZ');
    EUL(:, k) = n;
    [x,y,z] = dcm2angle(oControl.D_,'XYZ');
    EUL_(:, k)  = [x,y,z]';
    FG_(:, k)    = oControl.fg_;

    V(:, k)        = oDrone.v;    % Salva a velocidade linear real
    W(:, k)        = oDrone.w;    % Salva a velocidade angular real
    ALFA_LOG(:, k) = alfa_;       % Salva o comando de atitude vindo do Guidance
end

tempo_simulacao = toc;
fprintf('Simulação concluída em %.4f segundos.\n', tempo_simulacao);

% Geração dos gráficos
disp('Gerando gráficos...');

%%%%%%%%%%%%%%%%%%%%%%%%% PLOTS DE TESTE %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
figure;
for i = 1:3
    subplot(3,1,i)
    hold on
    plot(t,R(i,:)), plot(t,R_(i,:))
    title("Deslocamento em x, y e z em relação ao comando")
end

figure;
for i = 1:3
    subplot(3,1,i)
    hold on
    plot(t,F_log(i,:))
    title("Força virtual em x, y e z")
end

figure;
for i = 1:3
    subplot(3,1,i)
    hold on
    plot(t,TAU(i,:))
    title("Torque em x, y e z")
end

figure;
for i = 1:6
    subplot(3,2,i)
    hold on
    plot(t,ETA(i,:))
    title("ETAS advindos da alocação de controle")
end

figure;
for i = 1:3
    subplot(3,1,i)
    hold on
    plot(t,EUL(i,:)), plot(t, EUL_(i,:))
    title("Ângulos de Euler")
end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% % Configurações Globais de Qualidade (Estilo LaTeX)
% set(0, 'DefaultTextInterpreter', 'latex');
% set(0, 'DefaultLegendInterpreter', 'latex');
% set(0, 'DefaultAxesTickLabelInterpreter', 'latex');
% 
% % Forçar cores padrão (Texto Preto, Fundo Branco)
% set(0, 'DefaultFigureColor', 'w');
% set(0, 'DefaultAxesColor', 'w');
% set(0, 'DefaultTextColor', 'k');
% set(0, 'DefaultAxesXColor', 'k');
% set(0, 'DefaultAxesYColor', 'k');
% set(0, 'DefaultAxesZColor', 'k');
% 
% % Definições de Cores das Linhas
% azul    = [0, 0.4470, 0.7410];
% laranja = [0.8500, 0.3250, 0.0980];
% roxo    = [0.4940, 0.1840, 0.5560];
% 
% lw = 1.5;     % Espessura da linha
% fs = 11;      % Tamanho da fonte
% labels_xyz = {'x', 'y', 'z'};
% labels_6dof = {'x', 'y', 'z', '\phi', '\theta', '\psi'};
% 
% % Figura 1: Deslocamento em x, y e z
% fig1 = figure('Units', 'centimeters', 'Position', [2, 2, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     hold on;
%     p1 = plot(t, R(i,:), 'Color', azul, 'LineWidth', lw);
%     p2 = plot(t, R_(i,:), 'Color', laranja, 'LineWidth', lw);
% 
%     ylabel(sprintf('Desloc. $%s$ (m)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs;
%     ax.Box = 'on';
%     ax.Color = 'w';
%     ax.XColor = 'k';
%     ax.YColor = 'k';
% 
%     if i == 1
%         t_obj = title('Deslocamento em relac\~ao ao comando', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj, 'Color', 'k'); % Redundância de segurança para o Modo Escuro
%     end
%     if i == 3
%         xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
%         legend([p1, p2], {'Real', 'Comando'}, 'Orientation', 'horizontal', 'Location', 'southoutside');
%     end
% end
% 
% %--------------------------------------------------------------------------
% % Figura 2: Força Virtual (Estrutura Enxuta e Automatizada)
% fig2 = figure('Units', 'centimeters', 'Position', [4, 4, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     plot(t, F_log(i,:), 'Color', azul, 'LineWidth', lw);
%     ylabel(sprintf('For\\c{c}a $%s$ (N)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
% 
%     % Padronização dos eixos
%     ax.FontSize = fs;
%     ax.Box = 'on';
%     ax.Color = 'w';
%     ax.XColor = 'k';
%     ax.YColor = 'k';
% 
%     if i == 1
%         t_obj2 = title('Força Virtual em x, y e z', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj2, 'Color', 'k');
%     end
%     if i == 3
%         xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
%     end
% end
% %--------------------------------------------------------------------------
% 
% % Figura 3: Torques
% fig3 = figure('Units', 'centimeters', 'Position', [6, 6, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     plot(t, TAU(i,:), 'Color', roxo, 'LineWidth', lw);
% 
%     ylabel(sprintf('Torque $%s$ (N$\\cdot$m)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs;
%     ax.Box = 'on';
%     ax.Color = 'w';
%     ax.XColor = 'k';
%     ax.YColor = 'k';
% 
%     if i == 1
%         t_obj3 = title('Torque em $x$, $y$ e $z$', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj3, 'Color', 'k');
%     end
%     if i == 3
%         xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
%     end
% end
% 
% % Figura 4: ETAs (Alocação de Controle)
% fig4 = figure('Units', 'centimeters', 'Position', [8, 8, 18, 14], 'Color', 'w');
% for i = 1:6
%     ax = subplot(3, 2, i);
%     plot(t, ETA(i,:), 'Color', azul, 'LineWidth', lw);
% 
%     % Agora o eixo Y mostra a escala numérica real dos dados de ETA(i,:)
%     % E adicionamos um título individual claro para cada estado do vetor ETA
%    t_obj_eta = title(sprintf('$\\eta_{%d}$', i), 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
%    set(t_obj_eta, 'Color', 'k');
% 
%     grid on;
%     ax.FontSize = fs;
%     ax.Box = 'on';
%     ax.Color = 'w';
%     ax.XColor = 'k';
%     ax.YColor = 'k';
% 
%     % Rótulo lateral genérico apenas para indicar a unidade ou a variável se necessário
%     ylabel(sprintf('$\\eta_{%d}$', i), 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
% 
%     if i == 5 || i == 6
%         xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k');
%     end
% end
% % Título geral da alocação de controle fixado no topo em preto
% sgt = sgtitle('$\eta$ advindos da alocac\~ao de controle', 'FontSize', fs+2, 'Interpreter', 'latex');
% set(sgt, 'Color', 'k');
% 
% % --- SCRIPT DE EXPORTAÇÃO AUTOMÁTICA ---
% % Remova o '%' das linhas abaixo para exportar as imagens com as correções aplicadas:
% %
% exportgraphics(fig1, 'deslocamentos.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig2, 'forca_virtual.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig3, 'torques.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig4, 'etas_alocacao.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% 
% %% %%%%%%%%%%%%%%%%%%%%%%% NOVOS PLOTS CONFIGURADOS %%%%%%%%%%%%%%%%%%%%%%%
% % NOTA: Para que esta célula funcione perfeitamente, certifique-se de ter 
% % inicializado e armazenado os seguintes logs dentro do seu laço principal:
% % - Velocidade linear: oDrone.v (salvar em um array V)
% % - Velocidade angular: oDrone.w (salvar em um array W)
% % - Comando de atitude: alfa_ (salvar em um array ALFA_)
% % - Comando de força de controle: oControl.f_ (já existente em F_log)
% % - Comando de torque de controle: oControl.taub_ (já existente em TAU)
% % - Empuxos nos atuadores: (Seu vetor de forças individuais ou ETA)
% 
% % --- Inicializações adicionais sugeridas (coloque antes do laço 'for', se ainda não fez):
% % V = zeros(3, N); W = zeros(3, N); ALFA_LOG = zeros(3, N);
% % --- Armazenamento interno (coloque dentro do seu laço 'for'):
% % V(:, k) = oDrone.v; W(:, k) = oDrone.w; ALFA_LOG(:, k) = alfa_;
% 
% % Configurações globais de redundância (Segurança para o mesmo padrão)
% set(0, 'DefaultTextInterpreter', 'latex');
% set(0, 'DefaultLegendInterpreter', 'latex');
% set(0, 'DefaultAxesTickLabelInterpreter', 'latex');
% set(0, 'DefaultFigureColor', 'w');
% 
% % Definição das cores idênticas
% azul    = [0, 0.4470, 0.7410];
% laranja = [0.8500, 0.3250, 0.0980];
% roxo    = [0.4940, 0.1840, 0.5560];
% lw = 1.5;     % Espessura da linha
% fs = 11;      % Tamanho da fonte
% labels_xyz = {'x', 'y', 'z'};
% labels_pqr = {'p', 'q', 'r'};
% labels_att = {'\phi', '\theta', '\psi'};
% 
% % -------------------------------------------------------------------------
% % FIGURA 5: Velocidade Linear do Drone
% fig5 = figure('Units', 'centimeters', 'Position', [10, 2, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     % Caso não tenha criado o vetor 'V', substitua pelo log correspondente da velocidade
%     if exist('V', 'var'), plot(t, V(i,:), 'Color', azul, 'LineWidth', lw); end
%     ylabel(sprintf('Vel. $%s$ (m/s)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     if i == 1
%         t_obj5 = title('Velocidade Linear do Drone', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj5, 'Color', 'k');
%     end
%     if i == 3, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% 
% % -------------------------------------------------------------------------
% % FIGURA 6: Velocidade Angular do Drone
% fig6 = figure('Units', 'centimeters', 'Position', [12, 4, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     if exist('W', 'var'), plot(t, W(i,:), 'Color', roxo, 'LineWidth', lw); end
%     ylabel(sprintf('Vel. ang. $%s$ (rad/s)', labels_pqr{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     if i == 1
%         t_obj6 = title('Velocidade Angular no Corpo ($p, q, r$)', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj6, 'Color', 'k');
%     end
%     if i == 3, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% 
% % -------------------------------------------------------------------------
% % FIGURA 7: Comando de Atitude (Referências geradas pelo Guidance)
% fig7 = figure('Units', 'centimeters', 'Position', [14, 6, 16, 12], 'Color', 'w');
% for i = 1:3
%     ax = subplot(3, 1, i);
%     if exist('ALFA_LOG', 'var'), plot(t, ALFA_LOG(i,:), 'Color', laranja, 'LineWidth', lw); end
%     ylabel(sprintf('Comando $%s$ (rad)', labels_att{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     if i == 1
%         t_obj7 = title('Comando de Atitude Referenciado ($\phi_d, \theta_d, \psi_d$)', 'FontSize', fs+2, 'Color', 'k');
%         set(t_obj7, 'Color', 'k');
%     end
%     if i == 3, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% 
% % -------------------------------------------------------------------------
% % FIGURA 8: Comandos de Força e Torque de Controle (Esforços de Controle CAP)
% fig8 = figure('Units', 'centimeters', 'Position', [2, 14, 18, 12], 'Color', 'w');
% % Forças Virtuais (Subplots coluna 1)
% for i = 1:3
%     ax = subplot(3, 2, 2*i-1);
%     plot(t, F_log(i,:), 'Color', azul, 'LineWidth', lw);
%     ylabel(sprintf('$u_f_%s$ (N)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     if i == 3, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% % Torques Virtuais (Subplots coluna 2)
% for i = 1:3
%     ax = subplot(3, 2, 2*i);
%     plot(t, TAU(i,:), 'Color', roxo, 'LineWidth', lw);
%     ylabel(sprintf('$u_\\tau_%s$ (N$\\cdot$m)', labels_xyz{i}), 'FontSize', fs, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     if i == 3, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% sgt_cmd = sgtitle('Comandos de Esfor\c{c}os de Controle (CAP)', 'FontSize', fs+2, 'Interpreter', 'latex');
% set(sgt_cmd, 'Color', 'k');
% 
% % -------------------------------------------------------------------------
% % FIGURA 9: Empuxo nos Atuadores (Força de Entrada de Cada Rotor)
% % Nota: Se o seu vetor ETA já for o empuxo (N) de cada rotor, este plot está pronto. 
% % Se ETA for rotação (rad/s), multiplicamos por k_f aqui para visualizar o Empuxo (N).
% fig9 = figure('Units', 'centimeters', 'Position', [4, 14, 18, 14], 'Color', 'w');
% for i = 1:6
%     ax = subplot(3, 2, i);
% 
%     % Ajuste automático: Se o valor máximo for muito alto, assume rotação e converte para Força (N)
%     if max(ETA(i,:)) > 50
%         empuxo_rotor = sDrone.k_f * (ETA(i,:).^2); 
%         ylabel_str = sprintf('Empuxo $f_{%d}$ (N)', i);
%     else
%         empuxo_rotor = ETA(i,:); % Já está em Newtons
%         ylabel_str = sprintf('Sinal $\\eta_{%d}$', i);
%     end
% 
%     plot(t, empuxo_rotor, 'Color', azul, 'LineWidth', lw);
%     t_obj_emp = title(sprintf('Atuador %d', i), 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
%     set(t_obj_emp, 'Color', 'k');
%     grid on;
%     ax.FontSize = fs; ax.Box = 'on'; ax.Color = 'w'; ax.XColor = 'k'; ax.YColor = 'k';
%     ylabel(ylabel_str, 'FontSize', fs, 'Color', 'k', 'Interpreter', 'latex');
%     if i == 5 || i == 6, xlabel('Tempo (s)', 'FontSize', fs, 'Color', 'k'); end
% end
% sgt_emp = sgtitle('Empuxo / Sinais de Comando nos Atuadores', 'FontSize', fs+2, 'Interpreter', 'latex');
% set(sgt_emp, 'Color', 'k');
% 
% %--- SCRIPT DE EXPORTAÇÃO AUTOMÁTICA ADICIONAL ---
% exportgraphics(fig5, 'velocidade_linear.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig6, 'velocidade_angular.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig7, 'comando_atitude.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig8, 'comandos_esforcos.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');
% exportgraphics(fig9, 'empuxo_atuadores.pdf', 'ContentType', 'vector', 'BackgroundColor', 'none');