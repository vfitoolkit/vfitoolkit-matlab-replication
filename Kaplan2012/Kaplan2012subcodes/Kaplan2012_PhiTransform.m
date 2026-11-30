function [Params, phi_grid, phi_dist] = Kaplan2012_PhiTransform(Params, n_phi, n_alpha, alpha_dist, n_hbar, usehbar, Tauchen_q)
% The psipow -> phi transformation and the phi-dependent rebuilds, in one
% place. Used (i) by Kaplan2012.m at setup, and (ii) as the estimation's
% ParametrizeParamsFn -- the transformation depends on the ESTIMATED
% gamma, sigma, Ephipow and CVphipow, so it must be re-derived at every
% estimation parameter guess:
%   ParametrizeParamsFn = @(P) Kaplan2012_PhiTransform(P, n_phi, n_alpha, alpha_dist, n_hbar, usehbar, Tauchen_q);
% (the toolkit calls Parameters=ParametrizeParamsFn(Parameters), using
% only the first output).
%
% Kaplan's HourUtilPower spec (SetParameters.f90 L21-33): primitives
% Ephipow (location; his initial guess 0.4) and CVphipow (his 0.82,
% SMM-estimated), transformed to the phi multiplying the hours-disutility
% term:
%   Vlogphipow = log(CVphipow^2+1)
%   Elogphipow = log(Ephipow) - Vlogphipow/2
%   Elogphi = (1-gamma)*Elogphipow - (gamma+sigma)*log(targethours)
%   Vlogphi = ((1-gamma)^2)*Vlogphipow
%   Ephi    = exp(Elogphi + Vlogphi/2)
%
% Reads from Params: Ephipow, CVphipow, gamma, sigma, targethours;
%   plus (optionally) unemployprob and corr_hbar_phi for the age-1 hbar
%   distribution.
% Writes to Params: Vlogphipow, Elogphipow, Elogphi, sigma_logphi, Ephi,
%   phi.(phi<ii>alpha<aa>) for every permanent type;
%   statdist_phialpha (only when alpha_dist is provided non-empty);
%   inithbardist (only when unemployprob & corr_hbar_phi are in Params --
%   the age-1 phi-specific hbar distribution consumed by the
%   jequaloneDist function; mirrors the hbar_dist construction in
%   Kaplan2012.m, which depends on phi only via the ratio phi/Ephi, i.e.
%   on the spread sigma_logphi, not the location).
%
% Also returns phi_grid and phi_dist for the driver's own downstream use.

%% 1. The transformation
Params.Vlogphipow = log(Params.CVphipow^2+1);
Params.Elogphipow = log(Params.Ephipow) - Params.Vlogphipow/2;
Params.Elogphi    = (1-Params.gamma)*Params.Elogphipow - (Params.gamma+Params.sigma)*log(Params.targethours);
Params.sigma_logphi = sqrt(((1-Params.gamma)^2)*Params.Vlogphipow);
Params.Ephi       = exp(Params.Elogphi + Params.sigma_logphi^2/2);

%% 2. Discretize the phi distribution
if Params.sigma_logphi==0
    phi_grid = Params.Ephi*ones(n_phi,1);
    phi_dist = ones(1,n_phi)/n_phi;
else
    % Tauchen with hyperparameter Tauchen_q (see the discussion in
    % Kaplan2012.m: close to Tauchen-Hussey for so few points)
    [logphi_grid, pi_phi] = discretizeAR1_Tauchen(Params.Elogphi,0,Params.sigma_logphi,n_phi,Tauchen_q);
    phi_grid = exp(logphi_grid);
    mcmomentsoptions.calcautocorrelation = 0;
    [Ephi_grid,~,~,phi_dist] = MarkovChainMoments(phi_grid,pi_phi,mcmomentsoptions);
    % Normalize so that E[phi_grid] = Ephi exactly
    phi_grid = (Params.Ephi/Ephi_grid)*phi_grid;
end
for ii = 1:n_phi
    for aa = 1:n_alpha
        Params.phi.(['phi',num2str(ii),'alpha',num2str(aa)]) = phi_grid(ii);
    end
end

%% 3. Permanent-type distribution (needs alpha_dist)
if ~isempty(alpha_dist)
    Params.statdist_phialpha = kron(phi_dist, alpha_dist);
end

%% 4. Age-1 hbar distribution by phi type (for the jequaloneDist function)
% Mirrors the hbar_dist construction in Kaplan2012.m at age j=1.
if isfield(Params,'unemployprob') && isfield(Params,'corr_hbar_phi') && usehbar==1 && n_hbar>1
    inithbardist = zeros(n_hbar, n_phi);
    for phi_c = 1:n_phi
        phiratio = phi_grid(phi_c)/Params.Ephi;
        % Clamp the PROBABILITY h1 to its feasible range BEFORE building the column, so it always sums to one.
        % The old per-entry clamp AFTER building it broke mass-one at extreme phi/gamma guesses during the
        % estimation search ([h1;h1;0] sums to 2*h1>1 when h1>0.5 -- crashed the 2026-10-13 stage-1 run,
        % "jequaloneDist must be of mass one for each type i", via the highest-phi type).
        if n_hbar==2
            h1 = min(max((1+Params.corr_hbar_phi*phiratio)*Params.unemployprob(1),0),1);
            col = [h1; 1-h1];
        elseif n_hbar==3
            h1 = min(max((1+Params.corr_hbar_phi*phiratio)*Params.unemployprob(1)/2,0),0.5);
            col = [h1; h1; 1-2*h1];
        end
        inithbardist(:,phi_c) = col;
    end
    Params.inithbardist = inithbardist;
elseif usehbar==0 || n_hbar==1
    Params.inithbardist = ones(1, n_phi);
end

end
