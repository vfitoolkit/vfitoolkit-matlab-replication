function F=STY2004_ReturnFn_SS(d,aprime,a,nbar,z,alpha,e,r,theta,delta,g,gamma,kappa_j,kappa_jplus1,I_j,I_jplus1,sjm1,tau)
% STY2004 return function, social security economy (Section 4.2).
% d is a dummy decision (a single grid point) that the experienceassetze set-up requires; it plays no role.
% nbar: average labor endowment over the working life so far (eqn 11), the second endogenous state; its
% law of motion is STY2004_aprimeFn_nbar.
% Budget before retirement, eqn (9): c+(1+g)*aprime = a*R/x_h + n_h*(1-tau)*W
% Budget after retirement, eqn (12): c+aprime = a*R/x_h + B(nbar)*W. STY2004 print (1+g)*aprime only in the
% working-age budget; this is a typo (detrending applies to every agent), so (1+g)*aprime is used for both.
% Pension replacement, eqn (14), read with marginal rates 0.9, 0.32, 0.15 and bend points 0.3, 2, 4.1 (as
% printed the intercepts 0.27 and 0.81 are the values at the bend points 0.3 and 2: eqn (14) taken
% literally jumps at nbar=0.3); flat above 4.1, at 1.129 (printed: 1.1).
% Borrowing constraint: aprime >= -W*exp(kappa_{h+1}+alpha+z) while working, aprime>=0 from the last
% working age on (as STY2004_ReturnFn with borrowconstraint=1).

F=-Inf;
w=(1-theta)*((r+delta)/theta)^(theta/(theta-1));

if nbar<=0.3
    B=0.9*nbar;
elseif nbar<=2
    B=0.27+0.32*(nbar-0.3);
elseif nbar<=4.1
    B=0.27+0.32*1.7+0.15*(nbar-2);
else
    B=0.27+0.32*1.7+0.15*2.1;
end

c=a*(1+r)/sjm1+I_j*exp(kappa_j+alpha+z+e)*(1-tau)*w+(1-I_j)*B*w-(1+g)*aprime;

alimit=-I_jplus1*w*exp(kappa_jplus1+alpha+z);

if c>0 && aprime>=alimit
    F=(c^(1-gamma))/(1-gamma);
end

end
