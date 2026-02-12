% generate numerical bifurcation diagram using the Equilibria 
% page 6 of the ward et al. 2011 paper

clear all
close all
clc

VE_Het  = 0:0.001:1;  VE_Homo = VE_Het.^2; % embryonic cost

G_pp = NaN(4,length(VE_Het)); G_mp = G_pp; G_mm = G_pp;
Stab = NaN(size(G_pp)); % stability 1 = stable; 0 = unstable

[~,reg_B] = find(VE_Homo>VE_Het.*(1-VE_Het)); % Region B: feasible region for equilibrium (2)
[~,reg_C] = find(VE_Homo<=VE_Het.*(1-VE_Het)); % Region C

% (1) All non-Medea individuals
G_pp(1,:) = 1; 
G_mp(1,:) = 0; 
G_mm(1,:) = 0; 
Stab(1,:) = 1;

% (2) All three genotypes present in population
den = (VE_Homo - VE_Het + 1);
G_pp(2,:) = (VE_Het(:).^2-VE_Het(:)+VE_Homo(:))./den(:);
G_mm(2,:) = (1 + VE_Het(:).^2 - 2*VE_Het(:))./den(:);
G_mp(2,:) = 1 - G_pp(2,:) - G_mm(2,:);
Stab(2,reg_B) = 0;

% (3) No non-Medea individuals in the population
G_pp(3,:) = 0; 
G_mm(3,:) = VE_Homo./(2*VE_Het-VE_Homo); 
G_mp(3,:) = 1 - G_pp(3,:) - G_mm(3,:);
Stab(3,reg_B) = 1;
Stab(3,reg_C) = 0;

% (4) All Medea homozygous individuals in the population
G_pp(4,:) = 0; 
G_mp(4,:) = 0; 
G_mm(4,:) = 1; 
Stab(4,:) = 0;

p = 1/2*G_mp+G_mm;

gemColors = [
    0.0000    0.4470    0.7410   % blue
    0.9290    0.6940    0.1250   % yellow
    0.8500    0.3250    0.0980   % orange
    1    0    0   % red
];


%%
figure_setups;
hold on
for i = 1:4
    plot(VE_Het(Stab(i,:) == 1),p(i,Stab(i,:) == 1),'-','Color',gemColors(i,:));
    plot(VE_Het(Stab(i,:) == 0),p(i,Stab(i,:) == 0),'--','Color',gemColors(i,:));
end
axis([0 1 -0.01 1.01])
grid on
xlabel('VE')
ylabel('Medea allele freq')

%%

figure_setups;
hold on
for i = 1:4
    plot3(VE_Het(Stab(i,:) == 1), G_pp(i,Stab(i,:) == 1),G_mm(i,Stab(i,:) == 1),'-','Color',gemColors(i,:));
    plot3(VE_Het(Stab(i,:) == 0), G_pp(i,Stab(i,:) == 0),G_mm(i,Stab(i,:) == 0),'--','Color',gemColors(i,:));
end
xlabel('VE');
ylabel('$G_{++}$')
zlabel('$G_{mm}$')
% axis([-0.01 1.01 -0.01 1.01 -0.01 1.01])
view([40 20])