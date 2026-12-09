function hprime=Olivetti2006_aprimeFn(nf,nm,hf,hm,whicha,agej,delta,psi,hoursscale,eta0f,eta1f,eta2f,eta0m,eta1m,eta2m,chatf,chatm,HCreading)
% Next period human capital, the two experience assets (whicha=1: wife's hf, driven by nf; whicha=2: husband's
% hm, driven by nm). Olivetti (2006) eq (*) with eta(a)=eta0+eta1*a+eta2*a^2, a=age-19 (footnote 26), hours in
% annual units = hoursscale*n (footnote 33: time endowment 5000 hours a year).
%
% The paper estimates (*) on annual data and rescales to the 10-year model period by iterating the yearly law over the
% decade at constant hours (footnote 33). Four readings:
%   HCreading=1: footnote 33 literally: h'=h*prod_{k=0}^{9}[(1-delta)+eta(a_t+k)*(hoursscale*n)^psi]
%   HCreading=2: the yearly factor applied once per 10-year period, at the age at the start of the period:
%                h'=h*[(1-delta)+eta(a_t)*(hoursscale*n)^psi]
%   HCreading=3: the estimated equation (**) of Section 4.1, which is additive in logs, ln(h'/h)=ln(1-delta)+eta*n^psi,
%                iterated over the decade as in footnote 33:
%                h'=h*prod_{k=0}^{9}[(1-delta)*exp(eta(a_t+k)*(hoursscale*n)^psi)]
%   HCreading=4: the estimated equation itself, iterated over the decade: ln(1-delta) is replaced by the intercept the
%                regression estimates, chat (the constant plus the average of the year effects, so average price
%                growth over the decade is zero; the selection correction terms are left out), which comes with our
%                own PSID estimates of eta (Olivetti2006_PSIDDataWork); delta is not used:
%                h'=h*prod_{k=0}^{9}[exp(chat+eta(a_t+k)*(hoursscale*n)^psi)]
% where a_t=1+10*(agej-1) is age-19 at the start of model period agej (ages 20-29, 30-39, 40-49, 50-59).

if whicha==1
    n=nf;
    h=hf;
    e0=eta0f;
    e1=eta1f;
    e2=eta2f;
    chat=chatf;
else
    n=nm;
    h=hm;
    e0=eta0m;
    e1=eta1m;
    e2=eta2m;
    chat=chatm;
end

G=1;
if HCreading==1
    for kk=0:9
        ay=1+10*(agej-1)+kk;
        G=G*((1-delta)+(e0+e1*ay+e2*ay^2)*(hoursscale*n)^psi);
    end
elseif HCreading==2
    ay=1+10*(agej-1);
    G=(1-delta)+(e0+e1*ay+e2*ay^2)*(hoursscale*n)^psi;
elseif HCreading==3
    for kk=0:9
        ay=1+10*(agej-1)+kk;
        G=G*(1-delta)*exp((e0+e1*ay+e2*ay^2)*(hoursscale*n)^psi);
    end
else
    for kk=0:9
        ay=1+10*(agej-1)+kk;
        G=G*exp(chat+(e0+e1*ay+e2*ay^2)*(hoursscale*n)^psi);
    end
end

hprime=G*h;

end
