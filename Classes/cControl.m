classdef cControl
    
    properties
    
        % Control parameters
        
        K1              % prop gain position control
        K2              % deriv gain position control
        J               % inertia matrix
        m               % mass
        g               % gravity
        n_r             % number of rotors
        l               % arm
        delta           % frontal half angle
        k_f             % force coefficient
        k_m
        k               % kt/kf
        G
        %Ginv            % inverse of control alloc matrix   
        tau             % time const ref filter v_/wz_
        Ts              % sampling time
        alpha           % coeff ref filter v_/wz_
        alfa_
        
        % External variables
        
        r                % position 
        v                % velocity 
        D                % attitude matrix 
        w                % angular velocity 
        r_               % position command 
        v_               % velocity command
        a_               % comando de aceleração
        p_               % heading command 
        q                % quaternion

        Ji
        eta
        w_c
        omega_max
        omega_min
        f_max
        f_min
        A                % Matriz usada no alocador
        b                % Matriz usada no alocador
        options          % Menu de opções do alocador
        

        % Internal variable

        D_               % attitude matrix command 
        f_               % thrust commands
        taub_              % torque command in SB 
        fg_              % force command in SG 
        nG_              % normal direction command 
        tau_max
        u                % Vetor de controle virtual
        
        % Symbols
        
        e3               % (0,0,1)
        e2               % (0,1,0)
        e1               % (1,0,0)
   
    end
    
    methods
        % Função Construtora
        function obj = cControl (sControl)            
            % Initialization
            obj.K1      = sControl.K1;
            obj.K2      = sControl.K2;
            
            obj.J       = sControl.J;
            
            obj.m       = sControl.m;
            obj.g       = sControl.g;
            obj.l       = sControl.l;
            obj.tau_max = sControl.tau_max;
            obj.delta   = sControl.delta;
            obj.k_f     = sControl.k_f;
            obj.k       = sControl.k;
            obj.k_m     = sControl.k_m;
            obj.Ts      = 0.01;
                    
            obj.n_r = 6;
            obj.alfa_ = [0;0;0];
            obj.f_ = [0;0;0];
            obj.nG_ = [0;0;1];
            obj.taub_ = [0;0;0];
            obj.fg_ = [0;0;0]; 
            obj.D_ = zeros(3,3);
                                
            % Pre-computation
            obj.omega_max = obj.k_m;
            obj.omega_min = 0;
            obj.f_min = obj.k_f * (obj.omega_min^2) * ones(6, 1);
            obj.f_max = obj.k_f * (obj.omega_max^2) * ones(6, 1);
            obj.Ji = inv(obj.J);
            obj.e3 = [0;0;1];
            obj.e2 = [0;1;0];
            obj.e1 = [1;0;0];
            obj.eta = [0;0;0;0;0;0];
            obj.w_c = [0;0;0;0;0;0];
            obj.q = [0;0;0;1];
            obj.D = q2D(obj.q);

            alpha_deg = 15;
            alpha = deg2rad(alpha_deg); % Converte para radianos (0.2618 rad)

            obj.G = [1/2*sin(alpha), 1/2*sin(alpha), -1*sin(alpha), 1/2*sin(alpha), 1/2*sin(alpha), -1*sin(alpha);
                     -0.85*sin(alpha), 0.85*sin(alpha), 0, -0.85*sin(alpha), 0.85*sin(alpha), 0;
                     1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha);
                     0.5*obj.l*cos(alpha)+0.5*obj.k, -0.5*obj.l*cos(alpha)-0.5*obj.k, -obj.l*cos(alpha)+obj.k, -0.5*obj.l*cos(alpha)-0.5*obj.k, 0.5*obj.l*cos(alpha)+0.5*obj.k, obj.l*cos(alpha)-obj.k;
                     -0.85*obj.l*cos(alpha)+0.85*obj.k*sin(alpha), -0.85*obj.l*cos(alpha)-0.85*obj.k*sin(alpha), 0, 0.85*obj.l*cos(alpha)-0.85*obj.k*sin(alpha), 0.85*obj.l*cos(alpha)+0.85*obj.k*sin(alpha), 0;
                     -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha), -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha), -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha)];  

            %obj.Ginv = pinv(obj.G);     

            % Configuração do fmincon ou quadprog
            obj.options = optimoptions('quadprog', ...
                                       'Algorithm', 'interior-point-convex', ...
                                       'Display', 'none');
                
        end

        function obj = CAP(obj)
            obj.D_ = a2D(obj.alfa_);
            % Cálculo da matriz de atitude a partir do quatérnion
            obj.D = q2D(obj.q);
            % Erro de rastreio de atitude (DCM)
            D_til = obj.D*obj.D_'; % Cálculo do D_til
            % Erro de rastreio de atitude (Gibbs)
            p_til = D2g(D_til); % Cálculo do vetor do vetor de Gibbs usando a fórmula do mapa

            
            % Erro de rastreio de velocidade angular
            w_til = obj.w;
            % Definição da matriz B
            B = [(1/obj.m)*(obj.D_')*(D_til') zeros(3,3);
                 zeros(3,3) obj.Ji];

            % Definição de P(p_til), v_til ,w_til, w_ e phi
            w_ = [0; 0; 0];
            wdot_ = [0; 0; 0];
            P = 0.5*(p_til*p_til'+skew(p_til)+eye(3));
            r_til = obj.r-obj.r_;
            v_til = obj.v-obj.v_;
            
            %phi = (obj.Ji)*(obj.J*skew(w_til + D_til*w_))*(w_til + D_til*w_) + skew(w_til)*D_til*w_- D_til*wdot_;
            phi = (obj.Ji)*skew(obj.J*(w_til + D_til*w_))*(w_til + D_til*w_) + skew(w_til)*D_til*w_- D_til*wdot_;

            % Definição de f1 e f2
            f1 = [v_til; P*w_til];
            f2 = [-obj.g*obj.e3 - obj.a_; phi];

            % Definição de dPpw_dp
            dPpw_dp = 0.5*[(p_til*obj.e1'+obj.e1*p_til'+skew(obj.e1))*w_til,...
                           (p_til*obj.e2'+obj.e2*p_til'+skew(obj.e2))*w_til,...
                           (p_til*obj.e3'+obj.e3*p_til'+skew(obj.e3))*w_til];

            % Definição das derivadas de f1 e f2
            df1_dx1 = [zeros(3,3) zeros(3,3); zeros(3,3) dPpw_dp];
            df1_dx2 = [eye(3) zeros(3,3); zeros(3,3) P];
            
            x1 = [r_til; p_til];
            % GAMMA
            gamma = obj.K1*x1+obj.K2*f1;

            % LEI DE CONTROLE
            obj.u = -(df1_dx2*B) \ (df1_dx1*f1 + df1_dx2*f2 + gamma);

            % Extração da força virtual
            obj.f_ = obj.u(1:3);

            % Extração do torque virtual
            obj.taub_ = obj.u(4:6);

            %Saturação do comando de torque
            for i = 1:3
                if obj.taub_(i) > obj.tau_max(i)
                    obj.taub_(i) = obj.tau_max(i);
                elseif obj.taub_(i) < -obj.tau_max(i)
                    obj.taub_(i) = -obj.tau_max(i);
                end
            end 

            obj.u(4:6) = obj.taub_;
            disp(obj.u)
        end

        % Computation of the feasible set F_ineq and admissible set A
        function obj = feasible_set(obj)
            % Esta função monta a matriz A_ineq (Lambda) e o vetor b_ineq (lambda)
            % com base nos limites físicos mapeados no objeto.

            num_motores = 6; % Hexacóptero

            % Matriz Identidade para os limites superiores
            I = eye(num_motores);

            % Concatenação vertical conforme a expansão do polítopo de restrições
            % A_ineq (Lambda) terá dimensão 12 x 6
            obj.A = [ I; 
                     -I ];

            % Vetor b_ineq (lambda) terá dimensão 12 x 1
            obj.b = [ obj.f_max; 
                      -obj.f_min ];
        end

        % Alocação de Controle
        function obj = AC(obj)      
            % 1. Definir matrizes do problema padrão quadprog
            H = 2 * eye(6);       % Minimiza o quadrado das forças (energia)
            c = zeros(6, 1);      % Sem termo linear

            obj = obj.feasible_set();

            % Restrições de igualdade: Gamma * f = u_virtual
            Aeq = obj.G;      % Matriz 4x6 calculada na inicialização da classe
            beq = obj.u;      % Vetor 4x1 recebido como input

            % Limites de caixa (f_min e f_max já calculados no construtor da classe)
            lb = obj.f_min;       % Vetor 6x1 [0; 0; ...; 0]
            ub = obj.f_max;       % Vetor 6x1 [10; 10; ...; 10]

            % 2. Chamar o resolvedor quadprog
            [f_opt, ~, exitflag] = quadprog(H, c, obj.A, obj.b, Aeq, beq, lb, ub, [], obj.options);

            % 3. Tratar a saída numérica
            if exitflag < 0 || isempty(f_opt)
                warning('quadprog: Comando u_virtual é inviável (Saturação severa).');
                Hs = obj.G' * obj.G;
                cs = -obj.G' * obj.u;
                f_opt = quadprog(Hs, cs, obj.A, obj.b, [], [], [], [], [], obj.options);
            end

            % Remove resíduos numéricos negativos (ex: -1e-16) antes da raiz quadrada
            f_opt = max(0, f_opt);
            w_desejado = sqrt(f_opt ./ obj.k_f);
            obj.eta = w_desejado ./ obj.k_m;
            obj.eta = obj.eta(:);

            % Saturação de segurança final para garantir estritamente o intervalo [0, 1]
            obj.eta = min(max(obj.eta, 0), 1);

        end

        function obj = pseudoinverse(obj)
            % 1. Calcula a pseudoinversa da matriz Gamma
            Ginv = pinv(obj.G); % Dimensão resulta em 6 x 4

            efforts = Ginv*[obj.f_; obj.taub_];         
            % Saturação dos comandos de força de empuxo
            for i = 1:obj.n_r
                if efforts(i) > obj.f_max
                    efforts(i) = obj.f_max;
                elseif efforts(i) < obj.f_min
                    efforts(i) = obj.f_min;
                end
            end
            % Comando de velocidade dos rotores 
            for i = 1:obj.n_r
                obj.w_c(i) = sqrt(efforts(i)/obj.k_f);
                obj.eta(i) = obj.w_c(i)/obj.omega_max;
            end
        end
             
    end

end

