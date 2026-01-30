%% =========================================================
%  Figure 1A: Autosomal Medea (No Fitness Cost)
%  Full model + fitness calculations + plotting
% =========================================================

clear; clc; close all;

%% ---------------- Parameters ----------------
gens = 400;

% Medea killing parameters (Fig 1A)
t0 = 1.0;          % ++ offspring from M+ mothers die
t1 = 0.0;          % M+ offspring from MM mothers survive
mu0 = 1 - t0;
mu1 = 1 - t1;

% No fitness cost (Fig 1A condition)
VE_pp   = 1.0; VE_Het  = 1.0; VE_Homo = 1.0;
VD_pp   = 1.0; VD_Het  = 1.0; VD_Homo = 1.0;
VS_pp   = 1.0; VS_Het  = 1.0; VS_Homo = 1.0;

%% ---------------- Initial Conditions ----------------
% Male-only release of MM into wild population
% r = released MM males / wild-type males
r = 1/50;

SMM0 = r / (1 + r);
Spp0 = 1 / (1 + r);

GMM = 0;
GMp = SMM0;     % MM males x ++ females → all M+
Gpp = Spp0;

%% ---------------- Storage ----------------
GMM_hist = zeros(gens,1);
GMp_hist = zeros(gens,1);
Gpp_hist = zeros(gens,1);

p_hist   = zeros(gens,1);

W_hist   = zeros(gens,1);   % population mean fitness
wM_hist  = NaN(gens,1);     % Medea allele fitness
wP_hist  = NaN(gens,1);     % wild-type allele fitness

% Initial values
GMM_hist(1) = GMM;
GMp_hist(1) = GMp;
Gpp_hist(1) = Gpp;
p_hist(1)   = GMM + 0.5*GMp;

%% ================== Model Loop ==================
for g = 2:gens

    % Current allele frequencies
    p = GMM + 0.5*GMp; %This should be Medea allele frequencies
    q = 1 - p; % Wild-Type allele frequencies

    % Male and female genotype frequencies
    SMM = GMM; SMp = GMp; Spp = Gpp;
    DMM = GMM; DMp = GMp; Dpp = Gpp;

    % Apply fertility / fecundity
    wSMM = SMM * VS_Homo;
    wSMp = SMp * VS_Het;
    wSpp = Spp * VS_pp;

    wDMM = DMM * VD_Homo;
    wDMp = DMp * VD_Het;
    wDpp = Dpp * VD_pp;

    % Mating masses (father x mother)
    m11 = wSMM * wDMM;   % MM x MM
    m21 = wSMp * wDMM;   % M+ x MM
    m31 = wSpp * wDMM;   % ++ x MM

    m12 = wSMM * wDMp;   % MM x M+
    m22 = wSMp * wDMp;   % M+ x M+
    m32 = wSpp * wDMp;   % ++ x M+

    m13 = wSMM * wDpp;   % MM x ++
    m23 = wSMp * wDpp;   % M+ x ++
    m33 = wSpp * wDpp;   % ++ x ++

    % Offspring totals (surviving zygotes)
    off_GMM = 0;
    off_GMp = 0;
    off_Gpp = 0;

    % 1) MM x MM (mother MM)
    off_GMM = off_GMM + m11 * VE_Homo;

    % 2) M+ x MM (mother MM)
    off_GMM = off_GMM + m21 * 0.5 * VE_Homo;
    off_GMp = off_GMp + m21 * 0.5 * VE_Het * mu1;

    % 3) ++ x MM (mother MM)
    off_GMp = off_GMp + m31 * VE_Het * mu1;

    % 4) MM x M+ (mother M+)
    off_GMM = off_GMM + m12 * 0.5 * VE_Homo;
    off_GMp = off_GMp + m12 * 0.5 * VE_Het;

    % 5) M+ x M+ (mother M+)
    off_GMM = off_GMM + m22 * 0.25 * VE_Homo;
    off_GMp = off_GMp + m22 * 0.50 * VE_Het;
    off_Gpp = off_Gpp + m22 * 0.25 * mu0 * VE_pp;

    % 6) ++ x M+ (mother M+)
    off_GMp = off_GMp + m32 * 0.50 * VE_Het;
    off_Gpp = off_Gpp + m32 * 0.50 * mu0 * VE_pp;

    % 7) MM x ++ (mother ++)
    off_GMp = off_GMp + m13 * VE_Het;

    % 8) M+ x ++ (mother ++)
    off_GMp = off_GMp + m23 * 0.50 * VE_Het;
    off_Gpp = off_Gpp + m23 * 0.50 * VE_pp;

    % 9) ++ x ++ (mother ++)
    off_Gpp = off_Gpp + m33 * VE_pp;

    % Population mean fitness
    W = off_GMM + off_GMp + off_Gpp;
    W_hist(g) = W;

    % Next generation genotype frequencies
    GMM_next = off_GMM / W;
    GMp_next = off_GMp / W;
    Gpp_next = off_Gpp / W;

    % Next allele frequencies
    p_next = GMM_next + 0.5*GMp_next;
    q_next = 1 - p_next;

    % Allele marginal fitness (Fig 1A)
    if p > 0
        wM_hist(g) = (p_next / p) * W;
    end
    if q > 0
        wP_hist(g) = (q_next / q) * W;
    end

    % Update state
    GMM = GMM_next;
    GMp = GMp_next;
    Gpp = Gpp_next;

    % Store
    GMM_hist(g) = GMM;
    GMp_hist(g) = GMp;
    Gpp_hist(g) = Gpp;
    p_hist(g)   = p_next;
end

%% ================== Figure 1A Plot ==================
figure('Color','w'); hold on; box on;

plot(p_hist, Gpp_hist, 'LineWidth', 2); 
plot(p_hist, GMp_hist, 'LineWidth', 2);
plot(p_hist, GMM_hist, 'LineWidth', 2);

plot(p_hist, wM_hist, '--', 'LineWidth', 2);
plot(p_hist, wP_hist, '--', 'LineWidth', 2);
plot(p_hist, W_hist,  ':',  'LineWidth', 2);

xlabel('Medea allele frequency, p');
ylabel('Frequency / Fitness (relative)');
title('Figure 1A: Autosomal Medea (No Fitness Cost)');

legend( ...
    'G_{++}', ...
    'G_{M+}', ...
    'G_{MM}', ...
    'Medea allele fitness w_M', ...
    'Wild-type allele fitness w_+', ...
    'Population mean fitness \bar{W}', ...
    'Location','best');

xlim([0 1]);
ylim([0 1.1]);

hold on;
