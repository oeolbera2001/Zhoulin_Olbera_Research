% generate numerical bifurcation diagram by solving the system directly
clear all
% close all
clc

syms GMM GMp VE_Het

VE_Homo = VE_Het^2;
Gpp = 1 - GMM - GMp;
mu1 = 1; % survived from rescuing
mu0 = 0; % survived from Medea-killing

m11 = GMM * GMM;   % MM x MM
m21 = GMp * GMM;   % M+ x MM
m31 = Gpp * GMM;   % ++ x MM

m12 = GMM * GMp;   % MM x M+
m22 = GMp * GMp;   % M+ x M+
m32 = Gpp * GMp;   % ++ x M+

m13 = GMM * Gpp;   % MM x ++
m23 = GMp * Gpp;   % M+ x ++
m33 = Gpp * Gpp;   % ++ x ++

off_GMM = m11 * VE_Homo + m21 * 0.5 * VE_Homo + m12 * 0.5 * VE_Homo + m22 * 0.25 * VE_Homo;

off_GMp = m21 * 0.5 * VE_Het * mu1 + m31 * VE_Het * mu1 + m12 * 0.5 * VE_Het + m22 * 0.50 * VE_Het + ...
    m32 * 0.50 * VE_Het + m13 * VE_Het + m23 * 0.50 * VE_Het;

off_Gpp = m22 * 0.25 * mu0 + m32 * 0.50 * mu0 + m23 * 0.50 + m33;

W = off_GMM + off_GMp + off_Gpp;

GMM_next = off_GMM / W;
GMp_next = off_GMp / W;
Gpp_next = off_Gpp / W;

% Find the equilibria
out = solve([GMM == GMM_next, GMp == GMp_next],[GMM,GMp]);

F = [GMM_next; GMp_next];
Jac = simplify(jacobian(F, [GMM, GMp]));
VE_Het_vec  = 0.01:0.01:0.99;

nGMM = NaN(length(out.GMM),length(VE_Het_vec));
nGMp = NaN(length(out.GMp),length(VE_Het_vec));
stab = NaN(size(nGMM));

for VE_ind = 1:length(VE_Het_vec)
    nVE_Het = VE_Het_vec(VE_ind);
    for ind = 1:length(out.GMM)
        % evaluate the equilibria
        nGMM(ind,VE_ind) = double(subs(out.GMM(ind),[VE_Het],[nVE_Het]));
        nGMp(ind,VE_ind) = double(subs(out.GMp(ind),[VE_Het],[nVE_Het]));
        % evaluate the Jacobian
        nJac = double(subs(Jac, [GMM, GMp, VE_Het], [nGMM(ind,VE_ind), nGMp(ind,VE_ind), nVE_Het]));
        rho = abs(real(eig(nJac)));
        if rho < 1
            stab(ind,VE_ind) = 1; % stable
        else
            stab(ind,VE_ind) = 0; % unstable
        end
    end
end


nGpp = 1-nGMM-nGMp;
%% remove the biological-irrelevant solutions
[nsol,~] = size(nGMM);

eps1 = -eps;  eps2 = eps;

nGMp(nGMM<eps1 | nGMM>1+eps2) = NaN;
nGpp(nGMM<eps1 | nGMM>1+eps2) = NaN;
nGMM(nGMM<eps1 | nGMM>1+eps2) = NaN;

nGMM(nGMp<eps1 | nGMp>1+eps2) = NaN;
nGpp(nGMp<eps1 | nGMp>1+eps2) = NaN;
nGMp(nGMp<eps1 | nGMp>1+eps2) = NaN;

nGMp(nGpp<eps1 | nGpp>1+eps2) = NaN;
nGMM(nGMp<eps1 | nGMp>1+eps2) = NaN;
nGpp(nGpp<eps1 | nGpp>1+eps2) = NaN;

ind = [];
for i = 1:nsol
    if sum(~isnan(nGMM(i,:)))==0
        ind = [ind,i];
    end
end
if ~isempty(ind)
    nGMM(ind,:) = [];
    nGMp(ind,:) = [];
    nGpp(ind,:) = [];
    stab(ind,:) = [];
end
%%
% increased ordering in Allele frequency around VE=1
[~,ind_order] = sort(nGMM(:,end-1),'descend');
nGMM = nGMM(ind_order,:);
nGMp = nGMp(ind_order,:);
nGpp = nGpp(ind_order,:);
stab = stab(ind_order,:);

%%
figure_setups;
gemColors = [
    1    0    0   % red
    0.8500    0.3250    0.0980   % orange
    0.9290    0.6940    0.1250   % yellow
    0.0000    0.4470    0.7410   % blue
    ];
hold on

for i = 1:size(nGMM,1)
    scatter3(VE_Het_vec(stab(i,:) == 1),nGpp(i,stab(i,:) == 1),nGMM(i,stab(i,:) == 1),'Marker','o','MarkerFaceColor',gemColors(i,:),'MarkerEdgeColor',gemColors(i,:),'LineWidth',1)
    scatter3(VE_Het_vec(stab(i,:) == 0),nGpp(i,stab(i,:) == 0),nGMM(i,stab(i,:) == 0),'Marker','o','MarkerFaceColor','none','MarkerEdgeColor',gemColors(i,:),'LineWidth',1)
end
xlabel('VE');
ylabel('$G_{++}$')
zlabel('$G_{mm}$')
title(['$\mu_1=$',num2str(mu1),' (fraction of rescued)'])
view([32 20])
% view([0 0])
% axis([-0.01 1.01 -0.01 1.01 -0.01 1.01])
%%
figure_setups;
hold on

p = nGMM+0.5*nGMp;
for i = 1:size(nGMM,1)
    scatter(VE_Het_vec(stab(i,:) == 1),p(i,stab(i,:) == 1),'Marker','o','MarkerFaceColor',gemColors(i,:),'MarkerEdgeColor',gemColors(i,:),'LineWidth',1)
    scatter(VE_Het_vec(stab(i,:) == 0),p(i,stab(i,:) == 0),'Marker','o','MarkerFaceColor','none','MarkerEdgeColor',gemColors(i,:),'LineWidth',1)
end

xlabel('VE');
ylabel('Medea allele frequency ($p$)')
title(['$\mu_1=$',num2str(mu1),' (fraction of rescued)'])
