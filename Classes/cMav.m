classdef cMav    
    properties    
        % physical parameters
        
        n_r       % number of rotors
        k_f       % thrust coefficient
        f_max     % maximum thrust of a rotor
        f_min     % minimum thrust of a rotor
        k_m       % motor coefficient
        l        % arm length
        delta    % frontal half angle (zero for + config)
        m        % mass
        J       % inertia matrix
        Ji      % J inverse
        g        % gravity
        mu_m
       
        % simulation parameters
        
        h        % integration step
        
        % symbols
        
        e3
         
        % state variables
        
        r           % position
        v           % velocity 
        vp          % total acceleration
        w           % velocidade angular da planta
        omega       % velocidade angular de cada rotor 
        eta         % Comando dado para cada rotor
        omega_max   % Velocidade máxima do rotor [rad/s]
        omega_min   % Velocidade mínima do rotor [rad/s]
  
        % computed variables
        
        f         % thrust force
        k         % kt/kf
        f_real    % resulting force magnitude
        tau_real  % resulting torque in SB
        G         % allocation matrix
        q         % quaternion
   
    end
    
    methods      
        % Constructor       
        function obj = cMav(drone)      
            % Initialization
            obj.k_f   = drone.k_f;
            obj.k = drone.k;
            obj.k_m   = drone.k_m;
            obj.l    = drone.l;
            obj.delta= drone.delta;
            obj.m    = drone.m;
            obj.J   = drone.J;
            obj.mu_m = drone.mu_m;          
            obj.g    = drone.g;
            
          
            % Pre-computation:
            obj.r = [0;0;0];
            obj.v = [0;0;0];
            obj.w = [0;0;0];
            obj.h = 0.01;
            obj.n_r = 6;
            obj.omega = [0;0;0;0;0;0];
            obj.eta = [0;0;0;0;0;0];
            obj.tau_real = [0;0;0];
            obj.f_real   = [0;0;0];
            obj.f = [0;0;0;0;0;0];
            obj.q = [0;0;0;1];
            obj.e3 = [0;0;1];
            obj.omega_max = obj.k_m;
            obj.omega_min = 0;
            obj.f_max = obj.k_f*(obj.omega_max)^2;
            obj.f_min = obj.k_f*(obj.omega_min)^2;

            alpha_deg = 15;
            alpha = deg2rad(alpha_deg); % Converte para radianos (0.2618 rad)

            obj.G = [1/2*sin(alpha), 1/2*sin(alpha), -1*sin(alpha), 1/2*sin(alpha), 1/2*sin(alpha), -1*sin(alpha);
                     -0.85*sin(alpha), 0.85*sin(alpha), 0, -0.85*sin(alpha), 0.85*sin(alpha), 0;
                     1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha), 1*cos(alpha);
                     0.5*obj.l*cos(alpha)+0.5*obj.k, -0.5*obj.l*cos(alpha)-0.5*obj.k, -obj.l*cos(alpha)+obj.k, -0.5*obj.l*cos(alpha)-0.5*obj.k, 0.5*obj.l*cos(alpha)+0.5*obj.k, obj.l*cos(alpha)-obj.k;
                     -0.85*obj.l*cos(alpha)+0.85*obj.k*sin(alpha), -0.85*obj.l*cos(alpha)-0.85*obj.k*sin(alpha), 0, 0.85*obj.l*cos(alpha)-0.85*obj.k*sin(alpha), 0.85*obj.l*cos(alpha)+0.85*obj.k*sin(alpha), 0;
                     -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha), -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha), -obj.l*sin(alpha)+obj.k*cos(alpha), obj.l*sin(alpha)-obj.k*cos(alpha)];  

            obj.Ji = inv(obj.J);
            
        end
                   
        % Aerodynamics of the propellers
        function obj = propeller(obj)
            %Cálculo da força em cada rotor
            for i=1:obj.n_r 
                % obj.f(i) = obj.k_f*(obj.omega(i))*abs(obj.omega(i));
                obj.f(i) = obj.k_f*obj.omega(i)^2;
            end  
            %Saturação
            for i=1:obj.n_r
                %Talvez eu tenha que inverter aqui acabando com esse if...
                if obj.f(i)<0, obj.f(i) = 0; end
                if obj.f(i)>obj.f_max, obj.f(i) = obj.f_max; end
            end          
        end
        
        % Resulting efforts
        function obj = efforts(obj)
            %Alocação de esforços
            Vector = obj.G*obj.f;
            %Força resultante
            obj.f_real  = Vector(1:3);
            %Torque resultante
            obj.tau_real = Vector(4:6);  
        end

        % Dinâmica da Planta        
        function obj = dynamics(obj) 
            % Definição do vetor de estados
            x = [obj.r; obj.v; obj.q; obj.w; obj.omega];
            
            % Matriz de rotação a partir do quatérnion atual
            D = q2D(obj.q);
            
            % Montagem do vetor de derivadas (dx)
            dq = 0.5 * [        0,  obj.w(3), -obj.w(2),  obj.w(1);
                        -obj.w(3),         0,  obj.w(1),  obj.w(2);
                         obj.w(2), -obj.w(1),         0,  obj.w(3);
                        -obj.w(1), -obj.w(2), -obj.w(3),         0] * obj.q;

            dx = [obj.v;
                  (1/obj.m)*(-obj.m * obj.g * obj.e3 + D * obj.f_real); % Correção 1: Rotação de forças
                  dq;                                                    % Correção 3: Cinemática quatérnion
                  obj.Ji * (-skew(obj.w) * (obj.J * obj.w) + obj.tau_real); % Correção 2: Termo giroscópico negativo
                  (1/obj.mu_m)*(-obj.omega + obj.k_m * obj.eta)];

        
            % Integração numérica por Euler
            x = x + obj.h * dx;
 
            % Atualização dos estados
            obj.r = x(1:3);
            obj.v = x(4:6);
            obj.q = x(7:10) / norm(x(7:10)); % Garante quatérnion unitário
            obj.w = x(11:13);
            obj.omega = x(14:19);
            
            % Saturação da velocidade angular dos rotores
            for i = 1:obj.n_r
                if obj.omega(i) > obj.omega_max
                    obj.omega(i) = obj.omega_max;
                elseif obj.omega(i) < obj.omega_min
                    obj.omega(i) = obj.omega_min;
                end
            end
            
            % Detecção simples de solo (colisão com o chão Z=0)
            if obj.r(3) < 0
                obj.r(3) = 0;
                if obj.v(3) < 0
                    obj.v(3) = 0;
                end
            end
        end
         
    end
    
end


