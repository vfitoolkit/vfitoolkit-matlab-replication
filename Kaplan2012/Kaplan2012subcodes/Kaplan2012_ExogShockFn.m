function [s_grid,pi_s]=Kaplan2012_ExogShockFn(sigma_eta,rho_z,unemployprob,corr_hbar_phi,Ephi,phi, n_z, n_hbar)
% hbar depend on age, via unemployprob
% hbar also depends on permanent type phi (via phi, trivally)

[z_grid, pi_z]=discretizeAR1_FarmerToda(0,rho_z,sigma_eta,n_z);

if n_hbar==2
    hbar_grid=[0.8;1];
    
    % Due to correlation between hbar and phi the grid depends on phi
    % Note that unemployprob depends on age j
    hbar_dist=zeros(n_hbar,1);
    % (until 2026-10-13 this read Params.Ephi, which errors as there is no Params input here -- latent, n_hbar=3 is used)
    hbar_dist(1)=min(max((1+corr_hbar_phi*phi/Ephi)*unemployprob,0),1); % clamp the PROBABILITY so the pair always sums to one (extreme phi/gamma guesses during estimation push it out of [0,1])
    hbar_dist(2)=1-hbar_dist(1); % conditional on agej and phi_c
    
    pi_hbar=ones(n_hbar,1)*hbar_dist';
    
elseif n_hbar==3
    hbar_grid=[0.8-0.17;0.8+0.17; 1];
    
    % Due to correlation between hbar and phi the grid depends on phi
    % Note that unemployprob depends on age j
    hbar_dist=zeros(n_hbar,1);
    % Clamp the PROBABILITY h1 to [0,0.5] BEFORE building [h1;h1;1-2h1], so the column always sums to one. The old
    % per-entry clamp AFTER building it broke mass-one at extreme phi/gamma guesses during the estimation search
    % ([h1;h1;0] sums to 2*h1>1 when h1>0.5 -- crashed the 2026-10-13 stage-1 run via the highest-phi type).
    hbar_dist(1)=min(max((1+corr_hbar_phi*phi/Ephi)*unemployprob/2,0),0.5); % Now divided by 2
    hbar_dist(2)=hbar_dist(1); % conditional on agej and phi_c
    hbar_dist(3)=1-hbar_dist(1)-hbar_dist(2); % conditional on agej and phi_c
    
    pi_hbar=ones(n_hbar,1)*hbar_dist'; 

elseif n_hbar==1
    hbar_grid=1; % when hbar=1, it effectively is non-existent
    pi_hbar=1;
end

% Now put them together. 
s_grid=[z_grid; hbar_grid]; % Stack the column vectors for the grids
pi_s=kron(pi_hbar,pi_z); % Create joint transition matrix (note reverse ordering)

end