

function store_sim = medea_function(E1, E2, E3, F1, F2, F3, M1, M2, M3, t_final, vf)

    V = baseline_parameters2;
    V.vf = vf;

    % Adjusting the fitness values based off the vf input 
    V.vf = [1, vf, vf^2];
    V.vm = [1, vf, vf^2];
    V.ve = [1, vf, vf^2];
    
    for i = 1:3
        for j = 1:3
            V.phi(i,j) = V.phi11 * V.vf(i) * V.vm(j);
        end
    end
    
    X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
    tspan = linspace(0,t_final,200); % output time points
    
    %% time integration
    [t, X] = ode45(@(t, X) ODE2(t,X,V), tspan, X0);
    %disp(X)
    %% extract the solution variables 
    
    % E1_out = X(:,7);
    % E2_out = X(:,8);
    % E3_out = X(:,9);

    % store_sim = [t, E1_out, E2_out, E3_out];
    store_sim = [t, X];
end