function profiles = plot_fluence_overlay(outDir)
% Compare archived MC layer means and a matched finite-slab P1 solution.
% Run plot_fluence_overlay from this folder. No MCmatlab installation needed.
here=fileparts(mfilename('fullpath'));
if nargin==0, outDir=here; end
if ~isfolder(outDir), mkdir(outDir); end
profiles=table;
fig=figure('Visible','off','Color','white','Theme','light','Position',[40 60 1080 420]);
cleanup=onCleanup(@() close(fig));
layout=tiledlayout(fig,1,2,'TileSpacing','compact','Padding','compact');
for caseId=[31 32]
    s=load(fullfile(here,'archive',sprintf('case_%02d.mat',caseId)),'row','z','curves');
    p=s.row; z=double(s.z(:));
    assert(p.group=="main" && size(s.curves,1)==p.nz && size(s.curves,2)==5);
    assert(p.photons_per_batch==1e6 && p.g==0.9 && p.mu_s_prime==1);
    dz=p.depth_mm/p.nz;
    assert(max(abs(z-(((1:p.nz)'-0.5)*dz)))<1e-5);
    mc=mean(s.curves,2); mcSE=std(s.curves,0,2)/sqrt(size(s.curves,2));
    [p1,reflected,transmitted]=slabP1(p);
    assert(all(isfinite(p1) & p1>0));
    absFrac=p.mu_a*sum(p1)*dz;
    assert(abs(1-reflected-transmitted-absFrac)<1e-10);
    block=table(repmat(p.ratio,size(z)),z,mc,p1,mcSE, ...
        'VariableNames',{'r','z_mm','mc_phi_over_E0','p1_phi_over_E0','mc_se'});
    profiles=[profiles;block]; %#ok<AGROW>

    ax=nexttile(layout); hold(ax,'on');
    plot(ax,z,mc,'-','Color',[.02 .36 .46],'LineWidth',2.1,'DisplayName','Monte Carlo');
    plot(ax,z,p1,'--','Color',[.77 .29 .07],'LineWidth',2.1,'DisplayName','Diffusion (P_1)');
    xlabel(ax,'Depth z (mm)'); ylabel(ax,'\Phi(z)/E_0 (dimensionless)');
    title(ax,sprintf('r = %g',p.ratio),'FontSize',15);
    set(ax,'YGrid','on','GridAlpha',.12,'Box','off','TickDir','out', ...
        'FontName','Arial','FontSize',11,'XLim',[0 p.depth_mm], ...
        'YLim',[0 1.11*max([mc;p1])],'YScale','linear');
    legend(ax,'Location','northeast','Box','off');
    [~,id]=min(abs(z-1));
    fprintf('r=%g at z=%.8f mm: MC=%.9f, P1=%.9f; R=%.9g T=%.9g A=%.9g\n', ...
        p.ratio,z(id),mc(id),p1(id),reflected,transmitted,absFrac);
end
writetable(profiles,fullfile(outDir,'fluence_overlay.csv'));
exportgraphics(fig,fullfile(outDir,'fluence_overlay.png'),'Resolution',200, ...
    'BackgroundColor','white','Padding',12,'Units','pixels');
end

function [totalBin,R,T]=slabP1(p)
% Ordinary P1 moments for the scattered light, with unit incident irradiance.
% Akdemir et al. (2022), doi:10.1103/PhysRevA.105.033517, Eqs. A5/A10/A11.
ma=p.mu_a; ms=p.mu_s_per_mm; g=p.g; L=p.depth_mm;
tr=ma+p.mu_s_prime; D=1/(3*tr); k=sqrt(ma/D); t=ma+ms;
% phi_d=A*exp(-kz)+B*exp(-k(L-z))+H*exp(-tz).
% J=-D*phi_d' + g*ms/tr*exp(-tz) is positive toward the rear face.
assert(abs(t^2-k^2)>1e-8*t^2,'This benchmark form requires distinct exponents.');
H=-3*ms*(tr+g*t)/(t^2-k^2);
F=D*t*H+g*ms/tr;
e=exp(-k*L); directExit=exp(-t*L);
% Front: phi_d+2J=0. Rear: phi_d-2J=0. No inward diffuse current at either face.
M=[1+2*D*k, (1-2*D*k)*e; (1-2*D*k)*e, 1+2*D*k];
ab=M\[-H-2*F; (-H+2*F)*directExit]; A=ab(1); B=ab(2);

% Compare layer-volume means, integrating each exponential over each MC bin.
dz=L/p.nz; lo=(0:p.nz-1)'*dz; hi=lo+dz;
avgK=-expm1(-k*dz)/(k*dz); avgT=-expm1(-t*dz)/(t*dz);
totalBin=A*exp(-k*lo)*avgK+B*exp(-k*(L-hi))*avgK+(1+H)*exp(-t*lo)*avgT;
phi=@(z) A*exp(-k*z)+B*exp(-k*(L-z))+H*exp(-t*z);
J=@(z) D*k*(A*exp(-k*z)-B*exp(-k*(L-z)))+F*exp(-t*z);
R=-J(0); T=J(L)+directExit;
assert(max(abs([phi(0)+2*J(0),phi(L)-2*J(L)]))<1e-10);

% Independent two-point BVP solver for the original coupled moment equations.
ode=@(z,u) [3*g*ms*exp(-t*z)-3*tr*u(2);ms*exp(-t*z)-ma*u(1)];
bc=@(u,v) [u(1)+2*u(2);v(1)-2*v(2)];
mesh=unique([linspace(0,min(3/t,L),50),linspace(0,L,130)]);
sol=bvp4c(ode,bc,bvpinit(mesh,[0;0]),bvpset('RelTol',1e-8,'AbsTol',1e-10));
testZ=linspace(0,L,700); ref=deval(sol,testZ);
assert(max(abs(ref-[phi(testZ);J(testZ)]),[],'all')<2e-7);
end
