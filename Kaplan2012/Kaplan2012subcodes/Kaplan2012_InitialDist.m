function jequaloneDist = Kaplan2012_InitialDist(a_grid, z_grid, n_a, n_z, ...
    Pk0zero, Elogk0pos, Vlogk0pos, CORRlogk0apos, Elogk0neg, Vlogk0neg, CORRlogk0aneg, ...
    avgannualizedwage, sigma_alpha, alowerbar, initalphagrid, initepsdist, inithbardist, n_phi, n_alpha)
% Age-1 distribution over (a, z, hbar, epsilon), per permanent type, for
% the Kaplan (2012) replication. Follows the VFI Toolkit's
% jequaloneDist-as-function convention: first four inputs are
% (a_grid, z_grid, n_a, n_z); the remaining inputs are pulled from Params
% by name each time the toolkit evaluates the function (in particular at
% every parameter guess inside EstimateLifeCycleModel_PType_MethodOfMoments),
% so the initial distribution automatically tracks the estimated
% `alowerbar` and the wealth-units scale `avgannualizedwage`.
%
% Initial wealth (SetParameters.f90 L56-65, Simulate.f90 L30-60; our
% parameters are refitted from PSID by Kaplan2012_InitialWealthDist):
% conditional on alpha, a mixture of a "zero or negative" branch with
% probability Pk0zero(alpha index) where a = -avgannualizedwage*exp(N),
% truncated below at alowerbar (collapses to a point mass at 0 while
% alowerbar>=0), and a positive branch a = avgannualizedwage*exp(N);
% log|a| correlates with alpha within each branch via the
% conditional-normal regression form.
%
% Shocks at age 1: z_0 = 0 exactly (Kaplan footnote 12) -> point mass on
% the middle z gridpoint; epsilon from its age-1 iid distribution
% (initepsdist); hbar from its age-1 phi-specific distribution
% (inithbardist, n_hbar x n_phi).
%
% Inputs beyond the toolkit's first four:
%   Pk0zero          1 x n_alpha, P(a<=0) by alpha gridpoint
%   Elogk0pos/Vlogk0pos/CORRlogk0apos   positive-branch lognormal + corr
%   Elogk0neg/Vlogk0neg/CORRlogk0aneg   negative-branch lognormal + corr
%   avgannualizedwage  wealth-units conversion (the fit is in multiples
%                    of the average annualized wage, i.e. hourly wage x
%                    the 5200-hour time endowment -- Kaplan's Table-1
%                    unit; model counterpart is mean(exp(kappa_j)))
%   sigma_alpha      std dev of alpha (for the corr regression form)
%   alowerbar        borrowing limit (truncation of the negative branch)
%   initalphagrid    n_alpha x 1 alpha gridpoint values
%   initepsdist      n_epsilon x 1 age-1 epsilon probabilities
%   inithbardist     n_hbar x n_phi age-1 hbar probabilities by phi type
%   n_phi, n_alpha   permanent-type grid sizes
%
% Output: struct with fields phi<ii>alpha<aa> (matching Names_i), each of
% size [n_a, n_z(1), n_hbar, n_epsilon], each summing to 1 (type masses
% are handled by PTypeDistParamNames).
%
% NOTE: n_z here is the toolkit's n_s = [n_z, n_hbar]; z_grid is unused
% (only the middle-gridpoint index matters since z_0=0 on a symmetric
% grid).

nzz   = n_z(1);
if numel(n_z)>1
    nhbar = n_z(2);
else
    nhbar = 1;
end
n_epsilon = numel(initepsdist);

varalpha = sigma_alpha^2;
normcdf_ = @(x,mu,sd) 0.5*erfc(-(x-mu)./(sd*sqrt(2)));

a_grid = a_grid(:);
% If a_grid is stacked with other endogenous-state grids (not the case in
% this model: n_a is scalar), the first prod(n_a) entries are assets.
a_grid = a_grid(1:prod(n_a));

zinit = zeros(nzz,1); zinit((nzz+1)/2) = 1;   % z_0 = 0 (middle gridpoint)
epsinit = initepsdist(:);

% Asset-grid bin edges: midpoints between gridpoints, end bins absorb the
% tails (Fortran caps at kmax and truncates at the borrowing limit)
aedges = [-inf; (a_grid(1:end-1)+a_grid(2:end))/2; inf];
[~,albidx]     = min(abs(a_grid-alowerbar));
[~,azeroindex] = min(abs(a_grid-0));

jequaloneDist = struct();
for phi_c = 1:n_phi
    if nhbar==1
        hbarinit = 1;
    else
        hbarinit = inithbardist(:,phi_c);
    end
    for alpha_c = 1:n_alpha
        alphaval = initalphagrid(alpha_c);
        P0 = Pk0zero(alpha_c);
        % Conditional-normal regression form (mirrors Simulate.f90)
        muP = Elogk0pos + alphaval*CORRlogk0apos*sqrt(Vlogk0pos/varalpha);
        sdP = sqrt(Vlogk0pos*(1-CORRlogk0apos^2));
        muN = Elogk0neg + alphaval*CORRlogk0aneg*sqrt(Vlogk0neg/varalpha);
        sdN = sqrt(Vlogk0neg*(1-CORRlogk0aneg^2));

        adist = zeros(prod(n_a),1);
        % Positive branch, prob 1-P0: a = avgannualizedwage*exp(N(muP,sdP))
        for ii = find(a_grid'>0)
            lo = max(aedges(ii),0); hi = aedges(ii+1);
            adist(ii) = adist(ii)+(1-P0)*( normcdf_(log(hi/avgannualizedwage),muP,sdP) ...
                                          -normcdf_(log(lo/avgannualizedwage),muP,sdP) );
        end
        % Positive-branch mass in (0, upper edge of the zero bin] belongs
        % to the a=0 gridpoint (sizable while a_grid is coarse near zero)
        adist(azeroindex) = adist(azeroindex)+(1-P0)*normcdf_(log(aedges(azeroindex+1)/avgannualizedwage),muP,sdP);
        % Zero-or-negative branch, prob P0: a = -avgannualizedwage*exp(N(muN,sdN)),
        % truncated below at alowerbar (mass beyond the limit piles onto it)
        if alowerbar>=0
            adist(azeroindex) = adist(azeroindex)+P0;   % branch collapses to 0
        else
            for ii = find(a_grid'<0 & a_grid'>alowerbar)
                lo = max(aedges(ii),alowerbar); hi = min(aedges(ii+1),0);
                % a in (lo,hi] <=> log(-a) in [log(-hi), log(-lo))
                adist(ii) = adist(ii)+P0*( normcdf_(log(-lo/avgannualizedwage),muN,sdN) ...
                                          -normcdf_(log(-hi/avgannualizedwage),muN,sdN) );
            end
            % tail beyond the borrowing limit onto the limit gridpoint
            adist(albidx) = adist(albidx)+P0*(1-normcdf_(log(-alowerbar/avgannualizedwage),muN,sdN));
            % sliver of tiny |a| between the zero bin's lower edge and 0
            adist(azeroindex) = adist(azeroindex)+P0*normcdf_(log(-aedges(azeroindex)/avgannualizedwage),muN,sdN);
        end
        adist = adist/sum(adist);   % guard against discretization round-off

        jq = reshape(adist,[prod(n_a),1,1,1]).*reshape(zinit,[1,nzz,1,1]) ...
             .*reshape(hbarinit,[1,1,nhbar,1]).*reshape(epsinit,[1,1,1,n_epsilon]);
        jequaloneDist.(['phi',num2str(phi_c),'alpha',num2str(alpha_c)]) = jq;
    end
end

end
