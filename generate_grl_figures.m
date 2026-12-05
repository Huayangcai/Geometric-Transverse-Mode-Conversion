%% GRL: transformation-Maxwell geometry and estuarine mode conversion
% Exact transformed tensor: B=W*[1 mu*s; mu*s 1/W^2+mu^2*s^2].
% This self-contained MATLAB source generates four main and six SI 2x2 figures.
% Includes independent Q1 finite elements in the physical convergent geometry.
% MATLAB R2020a+ (no specialized toolboxes). Compatible with MATLAB R2025b.
% Revision: remove inapplicable eigs options, distinguish two mu values, save diagnostics.
% All figures use dimensionless variables. Synthetic results are not field data.

% Run from the directory containing main.tex and supporting.tex.
% MATLAB R2020a or later; no additional toolbox. Generates 10 four-panel figures.
% All calculations synthetic; exact-operator reference is a numerical BVP
% solution at finite transverse truncation, not an exact closed-form 2D solution.
clear; close all; clc
W0=1.4; mu=0.5; muRes=0.05; Om=2; R=0.1; yu=0.08; N=8; nx=160;
% mu: finite-convergence forced response; muRes: weak-convergence resonance.
% An observed, numerical first-order error is reported below.
assert(W0>0 && mu>=0 && muRes>=0 && Om>0 && R>=0 && yu>=0 && N>=4 && mod(N,2)==0); % require n=0,2,4
x=linspace(0,1,401); s=linspace(-.5,.5,151); n=0:2:N;
[C,T,K]=ops(n); D=1i*Om-R; kap2=Om*(Om+1i*R);
out=fullfile(fileparts(mfilename('fullpath')),'figures');
if ~exist(out,'dir'), mkdir(out); end
% Independent 2D Q1 solution uses transformed coordinates but no cosine basis.
% Mesh is deliberately independent of the longitudinal modal FEM.
Nx2=120; Ns2=32;
[A,P]=refsol(W0,mu,Om,R,yu,C,T,K,x,1e-10);
[F,xf,E]=fem(W0,mu,Om,R,yu,C,T,K,nx); F=interp1(xf,F.',x,'linear').';
[B,B0,Bp]=pert(W0,mu,Om,R,yu,n,x); Ah=B-Bp; Ah(1,:)=0;
pertRelAll=rmsn(A-B)/max(rmsn(A),eps);
pertRelHigher=rmsn(A(2:end,:)-B(2:end,:))/max(rmsn(A(2:end,:)),eps);
fprintf('Forced-response baseline mu=%.3f; resonance mu=%.3f\n',mu,muRes);
if mu > 0.2
    fprintf(2,['Scientific note: mu=%.3f is not small; ', ...
        'first-order errors = %.2f%% (all), %.2f%% (higher modes).\n'], ...
        mu,100*pertRelAll,100*pertRelHigher);
end
[Z2d,x2d,s2d,stats2d]=fem2d_physical(W0,mu,Om,R,yu,Nx2,Ns2);
[A2d,Z2dplot]=project2d(Z2d,x2d,s2d,n,x,s);
fprintf('Independent 2D vs modal reference (n=0,2): %.3e\n',rmsn(A2d(1:2,:)-A(1:2,:)));
fprintf('Independent 2D mouth maximum error: %.3e\n',stats2d.mouthError);

q=n*pi/W0; W=W0*exp(-mu*x);
phi=sqrt(2)*cos(n(:)*pi*(s+.5)); phi(1,:)=1;
dp=-sqrt(2)*n(:)*pi.*sin(n(:)*pi*(s+.5));
Zp=phi(2:end,:).'*Bp(2:end,:); Za=phi(2:end,:).'*A(2:end,:); Zb=phi(2:end,:).'*B(2:end,:);
ax=(kap2*sn(sqrt(kap2),1-x)+D*yu*cos(sqrt(kap2)*(1-x)))/(cos(sqrt(kap2))-D*yu*sn(sqrt(kap2),1));
Zpar=-mu*W0^2/2*(s(:).^2-1/12)*ax;
X=repmat(x,numel(s),1); Y=s(:)*W; jx=round(.4*(numel(x)-1))+1;
cc=lines(6);
%% Main Figure 1: geometry, reference spectrum, cutoff and coupling
tlo = fignew();
panel(tlo,1,'True coastline','$x$','$y$');
for a=[0 .2 .6], ww=W0*exp(-a*x); 
    h=plot(x,ww/2,'LineWidth',1.5,'DisplayName',sprintf('$\\mu=%.1f$',a));
    plot(x,-ww/2,'Color',h.Color,'LineWidth',1.5,'HandleVisibility','off'); end
legend('Location','best')
panel(tlo,2,'Equivalent shear tensor $B_\mathrm{XS}$','$x$','$s$');
[Sg,Xg]=meshgrid(linspace(-.5,.5,101),linspace(0,1,121));
Bg=mu*W0*exp(-mu*Xg).*Sg;
imagesc(linspace(0,1,121),linspace(-.5,.5,101),Bg.');
axis xy; colorbar; colormap(parula); 
ylim([-0.5 0.5])

panel(tlo,3,'Local cutoff (parallel-guide limit)','$x$','$\Omega_\mathrm{c,n}$');
for j=1:3, plot(x,j*pi/W0*exp(.22*x),'LineWidth',1.5,'DisplayName',sprintf('$n$=%d',j)); end
plot(x,5+0*x,'k--','DisplayName','Forcing'); legend1=legend('Location','NE');
set(legend1,...
    'Position',[0.304968439124732 0.28888523880293 0.114468531780257 0.120996737012676],...
    'Interpreter','latex',...
    'FontSize',12);
panel(tlo,4,'Geometric coupling','Mode $n$','Mode $m$');
[cf,~,~]=ops(0:N); imagesc(0:N,0:N,cf); axis image; set(gca,'YDir','normal'); colorbar; xlim([-.5 N+.5]); ylim([-.5 N+.5])
finish(out,'Fig1',tlo)
%% Main Figure 2: conversion law, boundary corrections, physical structure
tlo = fignew();
panel(tlo,1,'Geometric forcing','$x$','$|A_n^{p}|$');
for j=2:numel(n), plot(x,abs(Bp(j,:)),'LineWidth',1.5,'DisplayName',sprintf('$n$=%d',n(j))); end; legend('Location','best')
panel(tlo,2,'Particular plus boundary correction','$x$','$|A_2|$');
plot(x,abs(Bp(2,:)),'--',x,abs(Ah(2,:)),':',x,abs(B(2,:)),'-','LineWidth',1.6); legend('Particular','Boundary correction','Complete first order','Location','best')
panel(tlo,3,'Modal scaling','$n$','$|A_n^{p}|$');
loglog(n(2:end),abs(Bp(2:end,jx)),'o-',n(2:end),abs(Bp(2,jx))*(2./n(2:end)).^2,'k--','LineWidth',1.5); set(gca,'XScale','log','YScale','log'); legend('Particular','$n^{-2}$','Location','best')
panel(tlo,4,'Transverse elevation correction','$s$','$\mathrm{Re}(\delta Z)$');
plot(s,real(Zpar(:,jx)),'k-',s,real(Zp(:,jx)),'b--',s,real(Zb(:,jx)),'r-.','LineWidth',1.5); legend('Parabolic limit','Truncated particular','Complete first order','Location','best')
finish(out,'Fig2',tlo)
%% Main Figure 3: solution comparison and perturbation error
mv=[.0025 .005 .01 .02 .04 .08 .16 .32 .64]; ea=zeros(size(mv)); eh=ea; high=ea; ef=ea;
for j=1:numel(mv)
    a=refsol(W0,mv(j),Om,R,yu,C,T,K,x,1e-10); b=pert(W0,mv(j),Om,R,yu,n,x);
    [f,xx]=fem(W0,mv(j),Om,R,yu,C,T,K,nx); f=interp1(xx,f.',x,'linear').';
    ea(j)=rmsn(a-b); eh(j)=rmsn(a(2:end,:)-b(2:end,:)); high(j)=rmsn(a(2:end,:)); ef(j)=rmsn(a-f);
end
tlo = fignew();
for j=1:2
    panel(tlo,j,sprintf('Mode $n$=%d',n(j)),'$x$',sprintf('$|A_{%d}|$',n(j)));
    plot(x,abs(A(j,:)),'k-','LineWidth',1.7);
plot(x,abs(A2d(j,:)),'g--','LineWidth',1.3);
plot(x,abs(F(j,:)),'b:','LineWidth',1.3);
plot(x,abs(B(j,:)),'r-.','LineWidth',1.5);
if j==1
legend1=legend('Coupled modal reference','Independent 2D FEM','Longitudinal modal FEM','First order','Location','NW');
set(legend1,...
    'Position',[0.0900786291017212 0.822245824129233 0.240011939750184 0.120996737012676],...
    'Interpreter','latex',...
    'FontSize',12);
else
   legend('Coupled modal reference','Independent 2D FEM','Longitudinal modal FEM','First order','Location','South')
end
end
panel(tlo,3,'Absolute errors','$\mu$','Modal RMS error');
loglog(mv,ea,'o-',mv,eh,'s-',mv,ef,'d-',mv,ea(1)*(mv/mv(1)).^2,'k--','LineWidth',1.5); set(gca,'XScale','log','YScale','log'); hold on; loglog(mu,rmsn(A2d(1:2,:)-A(1:2,:)),'gp','MarkerSize',10,'MarkerFaceColor','g');
legend('All modes','Higher modes','Modal FEM','$O(\mu^2)$','2D FEM ($n$=0,2)','Location','best')
panel(tlo,4,'Mode excitation and relative error','$\mu$','Magnitude / ratio');
loglog(mv,high,'o-',mv,eh./high,'s-',mv,high(1)*mv/mv(1),'k--','LineWidth',1.5); set(gca,'XScale','log','YScale','log'); legend('Higher modes','Relative error','$O(\mu)$','Location','best')
finish(out,'Fig3',tlo)
%% Main Figure 4: avoided crossing and analytical splitting
% Free oscillation uses R=yu=0, homogeneous mouth and sealed head.
% First-order two-level matrix: lambda_a=9*pi^2/4, lambda_b=pi^2/4+q2^2.
% Diagonal shifts: da=1; db=2+2*q2^2*(1/2+2/pi^2); g=-3*sqrt(2).
wr=linspace(1.32,1.62,61); lr=zeros(2,numel(wr)); lp=lr; l0=lr;
for j=1:numel(wr)
    v=eigsGuide(wr(j),muRes,n,C,T,K,100); lr(:,j)=v(2:3);
    la=9*pi^2/4; lb=pi^2/4+(2*pi/wr(j))^2;
    l0(:,j)=sort([la;lb]); lp(:,j)=sort(eig([la+muRes, -3*sqrt(2)*muRes; -3*sqrt(2)*muRes,lb+muRes*(2+2*(2*pi/wr(j))^2*(.5+2/pi^2))]));
end
mg=[.005 .01 .02 .04 .08 .12]; gap=zeros(size(mg)); wc=gap;
for j=1:numel(mg)
    a=mg(j); fun=@(w) gapfun(w,a,n,C,T,K);
    [wc(j),gap(j)]=fminbnd(fun,1.35,1.65,optimset('TolX',1e-5,'Display','off'));
end
tlo = fignew();
panel(tlo,1,'Avoided crossing','$W_0$','$\Omega^2$'); h0=plot(wr,l0,'k--','LineWidth',1); h1=plot(wr,lr,'b-','LineWidth',1.6); h2=plot(wr,lp,'r:','LineWidth',1.6);
legend([h0(1),h1(1),h2(1)],'Rectangle','Coupled FEM','Two-mode theory','Location','NE')
panel(tlo,2,'Squared-frequency gap','$W_0$','$\Delta\Omega^2$'); plot(wr,lr(2,:)-lr(1,:),'b-',wr,lp(2,:)-lp(1,:),'r--','LineWidth',1.6); legend('Coupled FEM','Two-mode theory','Location','North')
panel(tlo,3,'Minimum gap','$\mu$','Minimum $\Delta\Omega^2$'); plot(mg,gap,'o-',mg,6*sqrt(2)*mg,'k--','LineWidth',1.6); legend('Coupled FEM','$6\sqrt{2}\,\mu$','Location','SE')
panel(tlo,4,'Two-mode mixing','Detuning $\Delta$','Upper-state modal weight'); dd=linspace(-2,2,300); wt=.5*(1+dd./sqrt(dd.^2+4*(3*sqrt(2)*muRes)^2)); plot(dd,wt,'b-',dd,1-wt,'r--','LineWidth',1.6); legend('Mode (2,0)','Mode (1,2)','Location','East')
finish(out,'Fig4',tlo)
%% Figure S1: exact geometry operators and finite remainder
[cf,tf,kf]=ops(0:N); S=tf-cf'*cf;
tlo = fignew();
panel(tlo,1,'First-order coupling','$n$','$m$'); imagesc(0:N,0:N,cf); axis image; set(gca,'YDir','normal'); colorbar
panel(tlo,2,'Second-order operator','$n$','$m$'); imagesc(0:N,0:N,tf); axis image; set(gca,'YDir','normal'); colorbar
panel(tlo,3,'Projection remainder','$n$','$m$'); imagesc(0:N,0:N,S); axis image; set(gca,'YDir','normal'); colorbar
panel(tlo,4,'Transverse stiffness','$n$','$K_{nn}$'); stem(0:N,diag(kf),'filled')
finish(out,'FigS1',tlo)
%% Figure S2: boundary and complex superposition diagnostics
tlo = fignew();
panel(tlo,1,'Real superposition','$x$','$\mathrm{Re}(A_2)$'); 
plot(x,real(Bp(2,:)),'--',x,real(Ah(2,:)),':',x,real(B(2,:)),'-','LineWidth',1.5); 
legend('Particular','Boundary correction','Complete','Location','SE')
panel(tlo,2,'Imaginary superposition','$x$','$\mathrm{Im}(A_2)$'); plot(x,imag(Bp(2,:)),'--',x,imag(Ah(2,:)),':',x,imag(B(2,:)),'-','LineWidth',1.5)
legend('Particular','Boundary correction','Complete','Location','NE')
panel(tlo,3,'Mouth residual','$n$','$|A_n(0)|$'); 
semilogy(n(2:end),max(abs(Bp(2:end,1)),eps),'o--',n(2:end),max(abs(B(2:end,1)),eps),'s-','LineWidth',1.5); 
set(gca,'YScale','log'); legend('Particular','Complete','Location','E')
panel(tlo,4,'Head residual','$n$','$|A_n''(1)-bA_n(1)|$'); b=D*yu; k=sqrt(kap2); den0=cos(k)-b*sn(k,1); 
aend=1/den0; fp=mu*sqrt(2)*kap2./q(2:end).^2*aend; rp=fp(:)-b*Bp(2:end,end);
rc=zeros(size(rp));
for j=2:numel(n), kn=sqrt(kap2-q(j)^2); dn=cos(kn)-b*sn(kn,1); r0=-Bp(j,1); r1=-rp(j-1); hx=(r0*b+r1*cos(kn))/dn; rc(j-1)=fp(j-1)+hx-b*B(j,end); end
semilogy(n(2:end),max(abs(rp),eps),'o--',n(2:end),max(abs(rc),eps),'s-','LineWidth',1.5); set(gca,'YScale','log'); 
legend('Particular','Complete','Location','E')
finish(out,'FigS2',tlo)
%% Figure S3: full fields and error on actual banks
tlo = fignew();
Zf=phi(2:end,:).'*F(2:end,:);
Z2dtrans=Z2dplot-trapz(s,Z2dplot,1);
cl=max([abs(real(Za(:)));abs(real(Zb(:)));abs(real(Zf(:)));abs(real(Z2dtrans(:)));eps]);
vals={real(Za),real(Z2dtrans),real(Zb),abs(Z2dtrans-Za)};
names={'Modal reference','Independent 2D FEM: mean-removed','First-order modal correction','2D-minus-modal transverse difference'};

for j=1:4, panel(tlo,j,names{j},'$x$','$y$'); surf(X,Y,vals{j},'EdgeColor','none'); view(2); axis tight; colorbar; 
    if j<4, caxis([-cl cl]); end; end
finish(out,'FigS3',tlo)
%% Figure S4: frequency sensitivity and cutoff
om=linspace(.3,8,160); ap=zeros(size(om)); ah=ap; ac=ap; detn=ap; det0=ap;
for j=1:numel(om)
    [bb,~,pp]=pert(W0,mu,om(j),R,yu,n(1:2),x); ap(j)=max(abs(pp(2,:))); ah(j)=max(abs(bb(2,:)-pp(2,:))); ac(j)=max(abs(bb(2,:)));
    k=sqrt(om(j)*(om(j)+1i*R)); b=(1i*om(j)-R)*yu; kn=sqrt(k^2-q(2)^2); detn(j)=abs(cos(kn)-b*sn(kn,1)); det0(j)=abs(cos(k)-b*sn(k,1));
end
tlo = fignew();
panel(tlo,1,'Frequency response','$\Omega$','Maximum $|A_2|$'); semilogy(om,ap,'--',om,ah,':',om,ac,'-','LineWidth',1.5); set(gca,'YScale','log'); legend('Particular','Correction','Complete')
panel(tlo,2,'Boundary determinants','$\Omega$','Magnitude'); semilogy(om,det0,om,detn,'LineWidth',1.5); set(gca,'YScale','log'); legend('$n$=0','$n$=2')
panel(tlo,3,'Damped free-mode wavenumber','$\Omega$','$\mathrm{Re}(k_2)$'); kn=sqrt(om.*(om+1i*R)-q(2)^2); plot(om,real(kn),'LineWidth',1.6); yl=ylim; plot([q(2) q(2)],yl,'k--'); ylim(yl)
panel(tlo,4,'Spatial attenuation','$\Omega$','$\mathrm{Im}(k_2)$'); plot(om,imag(kn),'LineWidth',1.6); yl=ylim; plot([q(2) q(2)],yl,'k--'); ylim(yl)
finish(out,'FigS4',tlo)
%% Figure S5: independent numerical convergence
ng=[20 40 80 160 320]; eg=zeros(size(ng)); ep=eg;
for j=1:numel(ng), [f,xx,e]=fem(W0,mu,Om,R,yu,C,T,K,ng(j)); a=refsol(W0,mu,Om,R,yu,C,T,K,xx,1e-10); eg(j)=rmsn(a-f); ep(j)=abs(e(1)-e(2)-e(3))/max(abs(e(1)),eps); end
nv=[2 4 6 8 12 16]; tn=zeros(size(nv)); th=tn; [ct,tt,kt]=ops(0:2:16); ar=refsol(W0,mu,Om,R,yu,ct,tt,kt,x,1e-11);
for j=1:numel(nv), [ct,tt,kt]=ops(0:2:nv(j)); a=refsol(W0,mu,Om,R,yu,ct,tt,kt,x,1e-10); tn(j)=rmsn(a(1:2,:)-ar(1:2,:)); th(j)=rmsn(a(2:end,:)); end
tlo = fignew();
panel(tlo,1,'Spatial convergence','Elements','Nodal RMS error'); loglog(ng,eg,'o-',ng,eg(1)*(ng(1)./ng).^2,'k--','LineWidth',1.5); set(gca,'XScale','log','YScale','log'); legend('FEM vs reference','$O(h^2)$')
panel(tlo,2,'Discrete power residual','Elements','Relative residual'); semilogy(ng,max(ep,eps),'o-','LineWidth',1.5); set(gca,'YScale','log')
panel(tlo,3,'Transverse truncation','Maximum mode','Error in n=0,2'); semilogy(nv,max(tn,eps),'o-','LineWidth',1.5); set(gca,'YScale','log')
grid2=[24 48 96 144]; err2=zeros(size(grid2));
for ig=1:numel(grid2)
    gx=grid2(ig); gs=max(8,round(gx/3));
    [uu,ux,us]=fem2d_physical(W0,mu,Om,R,yu,gx,gs);
    ua=project2d(uu,ux,us,n,x,s);
    err2(ig)=rmsn(ua(1:2,:)-A(1:2,:));
end
panel(tlo,4,'Independent 2D FEM refinement','2D longitudinal elements','RMS error in modes 0 and 2');
loglog(grid2,err2,'o-','LineWidth',1.5); set(gca,'XScale','log','YScale','log')
finish(out,'FigS5',tlo)
%% Figure S6: power and exact limiting cases
pow=.5*real(sum(conj(A).*P,1)/D); pbed=.5*R/abs(D)^2*(sum(abs(P).^2,1)./W+W.*mu^2.*real(sum(conj(A).*((T-C'*C)*A),1))+real(sum(conj(A).*(K*A),1))./W);
% Pbed reconstructed using finite-mode weak form; cumulative quadrature in x.
a0=refsol(W0,0,Om,R,yu,C,T,K,x,1e-10); at=refsol(W0,mu,Om,R,yu,C,T,K,x,1e-12);
mm=linspace(0,.12,13); fund=zeros(size(mm)); for j=1:numel(mm), v=eigsGuide(W0,mm(j),n,C,T,K,100); fund(j)=v(1); end
tlo = fignew();
panel(tlo,1,'Reference power identity','$x$','Mean power'); plot(x,pow,'k-',x,pow(1)-cumtrapz(x,pbed),'r--','LineWidth',1.5); 
legend('Flux','Input minus dissipation')
panel(tlo,2,'FEM passive balance','Channel','Mean power'); bar(E); set(gca,'XTick',1:3,'XTickLabel',{'Input','Bed','Radiation'})
panel(tlo,3,'One-dimensional benchmark','$x$','$|A_0|$'); plot(x,abs(A(1,:)),'k-',x,abs(oneD(mu,Om,R,yu,x)),'r--',x,abs(B0(1,:)),'b:','LineWidth',1.5); 
legend('Reference','Exact 1D','Rectangle','location','NW')
panel(tlo,4,'Fundamental resonance shift','$\mu$','$\Omega_{10}^2$'); plot(mm,fund-fund(1),'o-',mm,mm,'k--','LineWidth',1.5); 
legend('Coupled FEM shift','First order','location','NW')
finish(out,'FigS6',tlo)
v=polyfit(log(mv(1:4)),log(ea(1:4)),1); fprintf('All-mode small-mu error slope %.4f\n',v(1));
v=polyfit(log(mv(1:4)),log(eh(1:4)),1); fprintf('Higher-mode small-mu error slope %.4f\n',v(1));
v=polyfit(log(ng),log(eg),1); fprintf('FEM nodal error slope %.4f\n',v(1));
fprintf('Rectangle error %.3e; reference tolerance error %.3e\n',rmsn(a0-B0),rmsn(at-A));
fprintf('Baseline relative all-mode perturbation error %.8e\n',rmsn(A-B)/rmsn(A));
fprintf('Baseline relative higher-mode perturbation error %.8e\n',rmsn(A(2:end,:)-B(2:end,:))/rmsn(A(2:end,:)));
fprintf('Baseline relative FEM error %.8e\n',rmsn(A-F)/rmsn(A));
fprintf('Smallest-mu gap/mu %.8f (theory %.8f)\n',gap(1)/mg(1),6*sqrt(2));
fprintf('Complete mouth and head residuals %.3e %.3e\n',max(abs(B(2:end,1))),max(abs(rc)));
fprintf('Discrete FEM relative energy residual %.3e\n',abs(E(1)-E(2)-E(3))/max(abs(E(1)),eps));

fprintf('Reference energy residual (quadrature) %.3e\n',pow(1)-pow(end)-trapz(x,pbed));
fprintf('Transform determinant maximum deviation %.3e\n',tensor_identity(W0,mu));
fprintf('2D energy residual relative %.3e\n',stats2d.energyResidual);
fprintf('2D FEM relative modal error, n=0,2: %.3e\n',rmsn(A2d(1:2,:)-A(1:2,:))/rmsn(A(1:2,:)));
% Save the underlying numerical results for reproducibility.
save(fullfile(out,'results.mat'), ...
    'W0','mu','muRes','Om','R','yu','N','nx','Nx2','Ns2', ...
    'n','x','s','A','P','F','B','B0','Bp','C','T','K', ...
    'mv','ea','eh','high','ef','wr','lr','lp','l0', ...
    'mg','gap','wc','ng','eg','ep','nv','tn','th', ...
    'E','pow','pbed','mm','fund','A2d','Z2dplot', ...
    'x2d','s2d','stats2d','grid2','err2', ...
    'pertRelAll','pertRelHigher');
fprintf('Saved numerical data: %s\n',fullfile(out,'results.mat'));

function [C,T,K]=ops(n)
    [s,w]=gauss(max(80,8*max(n)+16)); s=s/2; w=w/2;
    n=n(:); f=sqrt(2)*cos(n*pi*(s(:).'+.5)); f(1,:)=1;
    df=-sqrt(2)*n*pi.*sin(n*pi*(s(:).'+.5)); sd=df.*s(:).';
    C=(f.*w(:).')*sd'; T=(sd.*w(:).')*sd'; K=diag((n*pi).^2);
    C(:,1)=0; T(:,1)=0; T(1,:)=0;
end
function [z,w]=gauss(n)
    j=(1:n-1)'; b=j./sqrt(4*j.^2-1);
    [v,l]=eig(diag(b,1)+diag(b,-1)); [z,i]=sort(diag(l)); w=2*v(1,i).^2; w=w(:);
end
function M=prop(x,W0,mu,k2,C,S,K)
    d=size(C,1); W=W0*exp(-mu*x); I=eye(d);
    % state is [A; P/W0]
    M=[-mu*C,W0*I/W; (K/W-k2*W*I+mu^2*W*S)/W0,mu*C'];
end
function [A,P]=refsol(W0,mu,Om,R,yu,C,T,K,x,tol)
    % Multiple shooting avoids exponential ill-conditioning of one long transfer.
    d=size(C,1); m=2*d; I=eye(d); S=T-C'*C; D=1i*Om-R; k2=Om*(Om+1i*R);
    rate=sqrt(max(diag(K)))/(W0*exp(-mu))+abs(sqrt(k2))+mu*norm(C);
    ns=max(12,ceil(rate/2)); t=linspace(0,1,ns+1);
    L=spalloc(m*(ns+1),m*(ns+1),2*m*m*ns+2*d*m);
    rhs=zeros(m*(ns+1),1); rhs(1)=1; L(1:d,1:d)=I;
    opt=odeset('RelTol',tol,'AbsTol',tol*.01);
    fun=@(xx,z) reshape(prop(xx,W0,mu,k2,C,S,K)*reshape(z,m,m),[],1);
    sol=cell(1,ns); J=eye(m);
    for j=1:ns
        sol{j}=ode45(fun,[t(j) t(j+1)],J(:),opt);
        Q=reshape(deval(sol{j},t(j+1)),m,m);
        row=d+(j-1)*m+(1:m); a=(j-1)*m+(1:m); b=j*m+(1:m);
        L(row,a)=-Q; L(row,b)=J;
    end
    row=d+ns*m+(1:d); a=ns*m+(1:m);
    L(row,a)=[-exp(-mu)*D*yu*I,I];
    z=reshape(L\rhs,m,[]); Y=zeros(m,numel(x));
    for j=1:ns
        if j<ns, ii=find(x>=t(j)&x<t(j+1)); else, ii=find(x>=t(j)&x<=t(j+1)); end
        if isempty(ii), continue; end
        Q=deval(sol{j},x(ii));
        for k=1:numel(ii), Y(:,ii(k))=reshape(Q(:,k),m,m)*z(:,j); end
    end
    A=Y(1:d,:); P=W0*Y(d+1:end,:);
end
function [A,x,E]=fem(W0,mu,Om,R,yu,C,T,K,nx)
    d=size(C,1); I=eye(d); h=1/nx; nd=d*(nx+1);
    [z,w]=gauss(4); H=spalloc(nd,nd,3*(nx+1)*d*d); M=H;
    for e=1:nx
        he=zeros(2*d); me=he;
        for j=1:numel(z)
            B=kron([(1-z(j))/2 (1+z(j))/2],I); G=kron([-1 1]/h,I);
            W=W0*exp(-mu*((e-1)*h+h*(1+z(j))/2)); wt=w(j)*h/2;
            he=he+wt*(W*(G'*G+mu*(G'*C*B+B'*C'*G)+mu^2*B'*T*B)+B'*K*B/W);
            me=me+wt*W*(B'*B);
        end
        id=(e-1)*d+(1:2*d); H(id,id)=H(id,id)+he; M(id,id)=M(id,id)+me;
    end
    D=1i*Om-R; L=H-Om*(Om+1i*R)*M; last=nx*d+(1:d);
    L(last,last)=L(last,last)-W0*exp(-mu)*D*yu*I;
    a=zeros(nd,1); a(1)=1; free=d+1:nd;
    a(free)=-L(free,free)\(L(free,1:d)*a(1:d));
    A=reshape(a,d,[]); x=linspace(0,1,nx+1); r=L*a;
    E=[.5*real(-a(1:d)'*r(1:d)/D), .5*R/abs(D)^2*real(a'*H*a), .5*W0*exp(-mu)*yu*sum(abs(a(last)).^2)];
end
function [A,A0,Ap]=pert(W0,mu,Om,R,yu,n,x)
    A=zeros(numel(n),numel(x)); A0=A; Ap=A;
    b=(1i*Om-R)*yu; k2=Om*(Om+1i*R); k=sqrt(k2);
    den=cos(k)-b*sn(k,1);
    if abs(den)<1e-12, error('Reference resonance: add damping or detune.'); end
    a=(cos(k*(1-x))-b*sn(k,1-x))/den;
    ax=(k2*sn(k,1-x)+b*cos(k*(1-x)))/den;
    A0(1,:)=a;
    % Uniform first-order correction: particular x*a/2 plus Robin correction.
    A(1,:)=a+mu*(x.*a/2-a(end)*sn(k,x)/(2*den));
    for j=2:numel(n)
        q=n(j)*pi/W0; kn=sqrt(k2-q^2); dn=cos(kn)-b*sn(kn,1);
        if abs(dn)<1e-12, error('Higher-mode resonance: add damping or detune.'); end
        f=-sqrt(2)*mu/q^2*ax; fx=sqrt(2)*mu*k2/q^2*a;
        L=(cos(kn*(1-x))-b*sn(kn,1-x))/dn;
        H=sn(kn,x)/dn;
        Ap(j,:)=f; A(j,:)=f-f(1)*L-(fx(end)-b*f(end))*H;
    end
end
function a=oneD(mu,Om,R,yu,x)
    b=(1i*Om-R)*yu-mu/2; k=sqrt(Om*(Om+1i*R)-mu^2/4);
    a=exp(mu*x/2).*(cos(k*(1-x))-b*sn(k,1-x))/(cos(k)-b*sn(k,1));
end
function y=sn(k,x)
    if abs(k)<1e-10, y=x; else, y=sin(k*x)/k; end
end
function r=rmsn(a)
    r=norm(a,'fro')/sqrt(size(a,2));
end

function [lam,V]=eigsGuide(W0,mu,n,C,T,K,nx)
    d=numel(n); I=eye(d); h=1/nx; nd=d*(nx+1);
    [z,w]=gauss(4); H=spalloc(nd,nd,3*(nx+1)*d*d); M=H;
    for e=1:nx
        he=zeros(2*d); me=he;
        for j=1:numel(z)
            B=kron([(1-z(j))/2 (1+z(j))/2],I); G=kron([-1 1]/h,I);
            W=W0*exp(-mu*((e-1)*h+h*(1+z(j))/2)); wt=w(j)*h/2;
            he=he+wt*(W*(G'*G+mu*(G'*C*B+B'*C'*G)+mu^2*B'*T*B)+B'*K*B/W);
            me=me+wt*W*(B'*B);
        end
        id=(e-1)*d+(1:2*d); H(id,id)=H(id,id)+he; M(id,id)=M(id,id)+me;
    end
    ix=d+1:nd; H=H(ix,ix); M=M(ix,ix); H=(H+H')/2; M=(M+M')/2;
    % Explicit symmetric H and M: eigs infers their matrix properties.
    % issym/isreal options are only applicable to function-handle inputs.
    opts=struct('tol',1e-10,'v0',ones(numel(ix),1));
    [V,D,flag]=eigs(H,M,3,0,opts);
    if flag~=0
        error('eigsGuide:NoConvergence', ...
            'Generalized eigs did not converge (W0=%.6g, mu=%.6g).',W0,mu);
    end
    [lam,ii]=sort(real(diag(D))); V=V(:,ii);
end
function tlo = fignew()
    width_cm  = 24.0;
    height_cm = 18.0;
    figure('Color','w','Units','centimeters', ...
           'Position',[2 2 width_cm height_cm]);
    tlo = tiledlayout(2,2,'Padding','compact','TileSpacing','compact');
end

function panel(tlo,k,t,xl,yl)
    ax = nexttile(tlo,k);
    hold(ax,'on'); box(ax,'on'); grid(ax,'on');
    title(ax,sprintf('(%c) %s',96+k,t),'FontWeight','normal','Interpreter','latex','FontSize',14);
    xlabel(ax,xl,'Interpreter','latex','FontSize',14);
    ylabel(ax,yl,'Interpreter','latex','FontSize',14);
    ax.TickLabelInterpreter = 'latex';
    ax.GridAlpha = 0.15;
    ax.MinorGridAlpha = 0.08;
    hold(ax,'on');
end

function finish(out,name,tlo)
    fig = ancestor(tlo,'figure');
    axesHandles = findall(fig,'Type','axes');
    set(axesHandles,'FontSize',14,'LineWidth',1.0,'Box','on','Layer','top');
    legendHandles = findall(fig,'Type','legend');
    % if ~isempty(legendHandles)
    %     set(legendHandles,'Interpreter','latex','FontSize',12);
    % end
    if ~isempty(legendHandles)
    set(legendHandles,'Interpreter','latex','FontSize',12);
    lg = findobj(legendHandles,'Type','legend');
    if isempty(lg)
        lg = findobj(gcf,'Type','legend');
    end
    set(lg,'Box','off');
end
    drawnow;
    savefig(fig,fullfile(out,[name '.fig']));
    % Rasterize the dense 2D colour field only; other PDFs remain vector.
    if strcmp(name,'FigS3')
        exportgraphics(tlo,fullfile(out,[name '.pdf']), ...
            'ContentType','image','Resolution',600,'BackgroundColor','white');
    else
        exportgraphics(tlo,fullfile(out,[name '.pdf']), ...
            'ContentType','vector','BackgroundColor','white');
    end
    exportgraphics(tlo,fullfile(out,[name '.png']), ...
        'Resolution',600,'BackgroundColor','white');
end

function g=gapfun(W,mu,n,C,T,K)
    l=eigsGuide(W,mu,n,C,T,K,100); g=l(3)-l(2);
end

function e=tensor_identity(W0,mu)
    x=linspace(0,1,41); s=linspace(-.5,.5,41); e=0;
    for i=1:numel(x)
        W=W0*exp(-mu*x(i));
        for j=1:numel(s)
            t=mu*W*s(j);
            B=[W,t;t,1/W+mu^2*W*s(j)^2];
            e=max(e,abs(det(B)-1));
        end
    end
end

function [Z,xnodes,snodes,stats]=fem2d_physical(W0,mu,Om,R,yu,Nx,Ns)
% Independent physical-domain FEM: Q1 elements on mapped convergent quads.
% No transverse cosine basis is used. The material tensor B is computed
% directly from the Jacobian at Gauss points. Dirichlet mouth, natural
% impermeable banks and passive Robin head.
    assert(Nx>=4 && Ns>=4 && W0>0);
    xnodes=linspace(0,1,Nx+1); snodes=linspace(-.5,.5,Ns+1);
    hx=1/Nx; hs=1/Ns; nu=(Nx+1)*(Ns+1);
    alloc=16*Nx*Ns; rows=zeros(alloc,1); cols=rows; kval=rows; mval=rows;
    [ga,gw]=gauss(2); ptr=0;
    for ix=1:Nx
        for js=1:Ns
            ids=[(ix-1)*(Ns+1)+js, ix*(Ns+1)+js, ix*(Ns+1)+js+1, (ix-1)*(Ns+1)+js+1];
            ke=zeros(4); me=ke;
            for ir=1:2
                rr=ga(ir);
                for it=1:2
                    tt=ga(it);
                    N=.25*[(1-rr)*(1-tt), (1+rr)*(1-tt), (1+rr)*(1+tt), (1-rr)*(1+tt)];
                    dNr=.25*[-(1-tt),1-tt,1+tt,-(1+tt)];
                    dNt=.25*[-(1-rr),-(1+rr),1+rr,1-rr];
                    G=[dNr*2/hx;dNt*2/hs];
                    X=xnodes(ix)+hx*(1+rr)/2;
                    S=snodes(js)+hs*(1+tt)/2; W=W0*exp(-mu*X);
                    tensor=[W,mu*W*S;mu*W*S,1/W+mu^2*W*S^2];
                    weight=gw(ir)*gw(it)*hx*hs/4;
                    ke=ke+weight*(G.'*tensor*G);
                    me=me+weight*W*(N.'*N);
                end
            end
            [ii,jj]=ndgrid(ids,ids);
            loc=ptr+(1:16);
            rows(loc)=ii(:); cols(loc)=jj(:); kval(loc)=ke(:); mval(loc)=me(:);
            ptr=ptr+16;
        end
    end
    H=sparse(rows,cols,kval,nu,nu); M=sparse(rows,cols,mval,nu,nu);
    D=1i*Om-R; k2=Om*(Om+1i*R);
    L=H-k2*M;
    % Robin head: Q_X = W D yu Z, integrated in S.
    head=Nx*(Ns+1)+(1:Ns+1);
    wh=W0*exp(-mu);
    for js=1:Ns
        ij=head(js:js+1);
        L(ij,ij)=L(ij,ij)-wh*D*yu*hs/6*[2 1;1 2];
    end
    prescribed=1:Ns+1; free=(Ns+2):nu;
    z=zeros(nu,1); z(prescribed)=1;
    z(free)=L(free,free)\(-L(free,prescribed)*z(prescribed));
    Z=reshape(z,Ns+1,Nx+1);
    reaction=L*z;
    Pin=.5*real(-z(prescribed)'*reaction(prescribed)/D);
    Pbed=.5*R/abs(D)^2*real(z'*H*z);
    % Reference exact head boundary integral of piecewise-linear trace.
    Rh=0;
    for j=1:Ns
        z1=z(head(j)); z2=z(head(j+1));
        Rh=Rh+hs/3*(abs(z1)^2+real(conj(z1)*z2)+abs(z2)^2);
    end
    Prad=.5*wh*yu*Rh;
    stats=struct('input',Pin,'bed',Pbed,'radiation',Prad,...
        'energyResidual',abs(Pin-Pbed-Prad)/max(abs(Pin),eps),...
        'mouthError',max(abs(Z(:,1)-1)),...
        'nodes',nu,'elements',Nx*Ns);
end

function [A,Zout]=project2d(Z,xnodes,snodes,modes,xout,sout)
% Exact Gauss projection of Q1-in-S elevation onto cosine modes, followed
% by longitudinal interpolation. Avoids the inaccurate nodal trapz
% projection for rapidly oscillating transverse modes.
    Ns=numel(snodes)-1; nm=numel(modes); nx=numel(xnodes);
    Agrid=zeros(nm,nx); [g,w]=gauss(6);
    for js=1:Ns
        hs=snodes(js+1)-snodes(js);
        for k=1:numel(g)
            S=snodes(js)+hs*(1+g(k))/2;
            z=(1-g(k))/2*Z(js,:)+(1+g(k))/2*Z(js+1,:);
            ph=sqrt(2)*cos(modes(:)*pi*(S+.5)); ph(1)=1;
            Agrid=Agrid+(hs/2*w(k))*ph*z;
        end
    end
    A=interp1(xnodes,Agrid.',xout,'linear').';
    [X,S]=meshgrid(xout,sout);
    Zout=interp2(xnodes,snodes,Z,X,S,'linear');
end
