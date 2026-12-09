function F=Olivetti2006_ReturnFn(nf,nm,aprime,a,hf,hm,agej,J,R,pif,pim,earningsscale,A,alphaf,alpham,b,rho,gammaj)
% Period return of the married couple, Olivetti (2006) Section 3.1:
%   ln(c) - A*[nm^alpham/alpham + (nf+cctf)^alphaf/alphaf] + b*ln(x),   x=(gammaj*cctf^rho+(1-gammaj)*s^rho)^(1/rho)
% Childcare (cctf = mother's time, s = market goods and services) is only produced in periods 2 and 3 (gammaj>0); in
% periods 1 and 4 (gammaj=0) there is no childcare and no b*ln(x) term. Father's childcare time is zero (the childcare
% function uses only maternal time, Section 3.1; footnote 15's version with fatherly time is not used).
%
% Budget (the period form of the lifetime budget in Section 3, a_1=a_{N+1}=0):
%   c+s+aprime=(1+R)*a+earningsscale*(pif*hf*nf+pim*hm*nm),
% with R the 10-year interest rate. Earnings are wage (pi_g*h_g) times hours as a fraction of the time endowment, as
% in the paper's budget constraint, times earningsscale: 1 is the paper's budget as printed; 50000 (5000 hours a year
% times 10 years) puts c, s and assets in ten-year dollars. With log utility the scale only matters through the
% childcare aggregate x, which combines time (cctf, unscaled) with goods (s, in the budget's units).
%
% cctf and s affect only the current period (no state), so they are solved inside the ReturnFn, given the spending
% E=c+s and the wife's market hours nf. The static problem is concave (ln x is concave since x is CES with rho<1).
%   s given cctf: FOC 1/(E-s)=b*(1-gammaj)*s^(rho-1)/D, D=gammaj*cctf^rho+(1-gammaj)*s^rho, rearranges to
%               phi(s)=(1-gammaj)*(1+b)*s+gammaj*cctf^rho*s^(1-rho)=b*(1-gammaj)*E, phi increasing and concave, root in
%               (0,b*E/(1+b)]: safeguarded Newton (bisection whenever a Newton step leaves the bracket).
%   cctf:         by the envelope theorem the derivative of the s-optimised objective is
%               g(cctf)=b*gammaj*cctf^(rho-1)/D-A*(nf+cctf)^(alphaf-1), decreasing, +Inf at cctf=0, so the root is found by
%               bisection on (0,1-nf]; if g(1-nf)>=0 the time constraint binds and cctf=1-nf.

F=-Inf;

E=(1+R)*a+earningsscale*(pif*hf*nf+pim*hm*nm)-aprime; % spending on c+s

if E>0
    if gammaj==0
        F=log(E)-A*(nm^alpham/alpham+nf^alphaf/alphaf);
    else
        cctfmax=1-nf;
        cctlo=0;
        ccthi=cctfmax;
        cctf=cctfmax;
        s=b*E/(1+b);
        D=gammaj*cctf^rho+(1-gammaj)*s^rho;
        for it=1:41
            if it>1
                cctf=(cctlo+ccthi)/2;
            end
            % s given cctf
            T=b*(1-gammaj)*E;
            slo=0;
            shi=b*E/(1+b);
            s=shi;
            for kk=1:30
                f=(1-gammaj)*(1+b)*s+gammaj*cctf^rho*s^(1-rho)-T;
                if f>0
                    shi=s;
                else
                    slo=s;
                end
                dphi=(1-gammaj)*(1+b)+gammaj*(1-rho)*cctf^rho*s^(-rho);
                snew=s-f/dphi;
                if snew<=slo || snew>=shi
                    snew=(slo+shi)/2;
                end
                s=snew;
            end
            D=gammaj*cctf^rho+(1-gammaj)*s^rho;
            g=b*gammaj*cctf^(rho-1)/D-A*(nf+cctf)^(alphaf-1);
            if it==1
                if g>=0 % time constraint binds: cctf=1-nf for all later iterations
                    cctlo=cctfmax;
                    ccthi=cctfmax;
                end
            else
                if g>0
                    cctlo=cctf;
                else
                    ccthi=cctf;
                end
            end
        end
        c=E-s;
        F=log(c)-A*(nm^alpham/alpham+(nf+cctf)^alphaf/alphaf)+(b/rho)*log(D);
    end
end

% No bequest, a_{N+1}=0 (Section 3): no debt left at the end of the last period
if agej==J && aprime<0
    F=-Inf;
end

end
