% This file was created in order to reduce computation time for finding
% population thresholds in the forward and reverse cases of the Medea
% system for the forward MEDEA case. 

% left_int and right_int are the left and right interval that you choose to
% find the threshold in.

% vf_vec is the fitness vectors 

function output = bisection_method(left_int, right_int, vf_vec, min_r_vec, E1, E2, E3, F1, F2, F3, M1, M2, M3,tfinal)

% tolerance and max iterations.
tol = 1; 
max_iteration = 100;
vf_store = NaN(size(vf_vec));

    for i = 1:length(vf_vec)
        disp(vf_vec(i))
        % Choose an interval [a,b] to look for a threshold.
        a = left_int;
        b = right_int;
        iter = 0; % Keeps track of iterations in the while loop
    
        % Forward simulations using a and b as introduction values for Medea
        % mosquitoes.
        a_int = medea_function(E1, E2, E3, F1, F2 + 0.5*a, F3, M1, M2 + 0.5*a, M3, tfinal, vf_vec(i));
        b_int = medea_function(E1, E2, E3, F1, F2 + 0.5*b, F3, M1, M2 + 0.5*b, M3, tfinal, vf_vec(i));
        E1_a = a_int(:,8);
        E1_b = b_int(:,8);
    
        % If the a value succeeds, then there is no need to continue looking for a
        % threshold. If b fails, the same logic holds. We check the last value of
        % the wild-type eggs. If they disapperar, population replacement is
        % successful.
        if E1_a(end) < 1
            min_r_vec(i) = a;
            continue
        elseif E1_b(end) >= 1
            disp("There is no minimum population found in your interval [a,b]")
            break
        end
    
        while (b-a) > tol && iter < max_iteration
            mid = (a + b) / 2;
            mid_int = medea_function(E1, E2, E3, F1, F2 + 0.5*mid, F3, M1, M2 + 0.5*mid, M3,tfinal,vf_vec(i));
            E1_mid = mid_int(:,8);
    
            if E1_mid(end) < 1
                b = mid;   % mid succeeded, so threshold is in [a, mid]
            else
                a = mid;   % mid failed, so threshold is in [mid, b]
            end
    
            iter = iter + 1;
            
        end
    
        min_r_vec(i) = floor(b); % Choose ceiling of b at the end of while loop
        vf_store(i) = vf_vec(i);
        output = [vf_store; min_r_vec];
    end

end