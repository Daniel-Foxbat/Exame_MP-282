classdef cGuidance
    properties
        % Configurações das Fases da Missão
        waypoints   % Matriz com as posições finais de cada fase [3 x 3]
        yaws        % Vetor com os yaws desejados em cada fase [1 x 3]
        duracoes    % Vetor com o tempo de duração de cada fase (tj) [1 x 3]
        
        % Estado da Máquina de Estados
        faseAtual   % 1 = Decolagem, 2 = Cruzeiro, 3 = Aterrissagem
        tLocal      % Cronômetro interno para a fase atual
        missaoConcluida % Flag booleana
        
        % Estados de Referência Atuais de cada fase
        r0          % Posição inicial da fase corrente [3x1]
        rj          % Posição final da fase corrente [3x1]
        D0          % Matriz de rotação inicial da fase corrente [3x3]
        Dj          % Matriz de rotação final da fase corrente [3x3]
        
        % Saídas calculadas para o Controlador
        lambda
        r_d         % Posição desejada
        D_d         % Orientação desejada (Matriz de Rotação)
        logRotRelativa 
    end
    
    methods
        % Construtor adaptado para a Missão de 3 Fases
        function obj = cGuidance (sGuidance)
            % Desempacota os dados da estrutura de entrada
            wp_dec = sGuidance.wp_decolagem(:);
            wp_cruz = sGuidance.wp_cruzeiro(:);
            wp_pouso = sGuidance.wp_pouso(:);
            
            obj.waypoints = [wp_dec, wp_cruz, wp_pouso];
            obj.yaws      = sGuidance.yaws;
            obj.duracoes  = sGuidance.duracoes;
            
            % Inicializa na fase 1 (Decolagem)
            obj.faseAtual = 1;
            obj.tLocal = 0;
            obj.missaoConcluida = false;
            
            % Define as condições iniciais da primeira fase (partindo da origem)
            obj.r0 = [0; 0; 0];
            obj.rj = obj.waypoints(:, 1);
            obj.D0 = eye(3); 
            obj.Dj = eul2rotm([0, 0, obj.yaws(1)], 'XYZ');
            
            % Pré-calcula álgebra de Lie para a fase 1
            RotRelativa = obj.Dj * (obj.D0');
            obj.logRotRelativa = logm(RotRelativa);
        end
        
        % Função que atualiza a lógica de tempo e transição de fases
        function obj = updateTime(obj, Ts)
            if obj.missaoConcluida, return; end
            
            obj.tLocal = obj.tLocal + Ts;
            tj_atual = obj.duracoes(obj.faseAtual);
            
            % Verifica se a fase atual terminou
            if obj.tLocal >= tj_atual
                if obj.faseAtual < 3
                    % Transiciona para a próxima fase
                    obj.r0 = obj.rj; % O início da próxima é o fim da anterior
                    obj.D0 = obj.Dj;
                    
                    obj.faseAtual = obj.faseAtual + 1;
                    obj.rj = obj.waypoints(:, obj.faseAtual);
                    obj.Dj = eul2rotm([0, 0, obj.yaws(obj.faseAtual)], 'XYZ');
                    
                    % Recalcula logm para a nova fase
                    RotRelativa = obj.Dj * (obj.D0');
                    obj.logRotRelativa = logm(RotRelativa);
                    
                    % Reseta o cronômetro local para a nova fase
                    obj.tLocal = 0;
                    fprintf('Transicionando para a Fase %d...\n', obj.faseAtual);
                else
                    obj.missaoConcluida = true;
                    fprintf('Missão Concluída com sucesso!\n');
                end
            end
        end
        
        % Calcula o Estado Desejado com Polinômio de Grau 9 (Crackle Contínuo)
        function obj = getDesiredState(obj)
            tj_atual = obj.duracoes(obj.faseAtual);
            
            % 1. Calcula tau local (entre 0 e 1)
            tau = max(0, min(obj.tLocal / tj_atual, 1));
            
            % 2. Polinômio de Grau 9 
            obj.lambda = 126*tau^5 - 420*tau^6 + 540*tau^7 - 315*tau^8 + 70*tau^9;
            
            % 3. Interpolação de Posição (LERP)
            obj.r_d = obj.r0 + obj.lambda * (obj.rj - obj.r0);

            % 4. Interpolação de Orientação (SLERP via Matriz Exponencial)
            obj.D_d = expm(obj.lambda * obj.logRotRelativa) * obj.D0;
        end
    end
end

