function F=STY2004_ReturnFn(aprime,a,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,borrowconstraint)
% STY2004 return function, economies without social security (B=0): benchmark, low wealth, rho sweep.
% States: a (beginning-of-period assets), z (persistent shock), alpha (fixed effect, a second z with an
% identity transition), e (transitory shock). Everything is detrended by the wage growth rate g.
% Budget, eqn (9): c+(1+g)*aprime = a*R/x_h + n_h*W, with R=1+r, x_h=sjm1 the probability of surviving
% from age h-1 to h (the survivor's premium of the fair annuity), n_h=exp(kappa_h+alpha+z+e) the labor
% endowment of a worker (I_j=1), zero for a retiree.
% Borrowing constraint, eqn (10):
%   borrowconstraint=1: aprime >= -W*exp(kappa_{h+1}+alpha+z) (STY2004 pg 621: no borrowing in excess of
%                       expected earnings next period; zero for the last working age, as next period is retired)
%   borrowconstraint=2: aprime >= -W, average earnings per worker (STY2004 Fig 6 caption)
% Retirees: aprime >= 0 (I_jplus1=0 makes both limits zero after the last working age).

F=-Inf;
w=(1-theta)*((r+delta)/theta)^(theta/(theta-1)); % wage from the firm's first-order conditions (Z=1)

c=a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*w-(1+g)*aprime;

if borrowconstraint==1
    alimit=-I_jplus1*w*exp(kappa_jplus1+alpha+z);
else
    alimit=-I_jplus1*w;
end

if c>0 && aprime>=alimit
    F=(c^(1-gamma))/(1-gamma);
end

end
