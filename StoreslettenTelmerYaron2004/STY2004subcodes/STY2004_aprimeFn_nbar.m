function nbarprime=STY2004_aprimeFn_nbar(d,nbar,z,alpha,e,kappa_j,I_j,Iyears,nbarmax)
% Law of motion of average lifetime labor endowment, STY2004 eqn (11) and (13):
%   working:  nbar' = nbar + n_h/I, n_h=exp(kappa_h+alpha+z+e), I=Iyears=43 working years
%   retired:  nbar' = nbar
% nbar is capped at nbarmax=4.1: the pension B(nbar) is flat above 4.1 and nbar never falls, so the cap is
% exact. d is the dummy decision of the experienceassetze set-up.
nbarprime=min(nbar+I_j*exp(kappa_j+alpha+z+e)/Iyears,nbarmax);
end
