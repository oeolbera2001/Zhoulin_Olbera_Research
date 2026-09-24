function store_sim = forward_medea_function(E1, E2, E3, F1, F2, F3, M1, M2, M3, t_final)

    
    X0 = [F1, F2, F3, M1, M2, M3, E1, E2, E3]; %inital conditions 
    tspan = linspace(0,t_final,200); % output time points
    
    %% time integration
    [t, X] = ode45(@(t, X) ODE(t,X), tspan, X0);
    %disp(X)
    %% extract the solution variables 
    
    E1_out = X(:,7);
    E2_out = X(:,8);
    E3_out = X(:,9);

    store_sim = [t, E1_out, E2_out, E3_out];
end