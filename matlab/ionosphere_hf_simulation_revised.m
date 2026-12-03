%% ionosphere_hf_simulation_revised.m
%
% Idealised Chapman-layer simulation of F2-layer variability and its effect
% on HF sky-wave Maximum Usable Frequency (MUF).  REVISED VERSION.
%
% Changes relative to the first submission (see response letter):
%   * mid-latitude site (45 N) instead of 20 N                (R1 #3)
%   * peak density from a continuity equation with linear (beta-type) loss
%     instead of Nm ~ sqrt(cos chi); gives an afternoon maximum and a
%     gradual post-sunset decay                              (R1 #2, #9, #13)
%   * spherical-Earth single-hop MUF using the virtual height  (R1 #4, R2 #5)
%   * storm MUF uses the storm hm (lowered AND raised cases)   (R1 #5, #7)
%   * Nm0 and hm tied to F10.7 through two stated anchor points (R1 #11)
%   * like-for-like sensitivity of foF2 to NmF2 depression     (R1 #6)
%   * optional validation block (bias / RMSE) for IRI or ionosonde foF2
%                                                             (R1 #8, R2 #1, #7)
%
% Figures written:
%   fig1_diurnal.png        (a) diurnal foF2, (b) diurnal MUF 2000 km
%   fig2_profiles.png       Chapman-alpha Ne(h): noon/midnight, storm cases
%   fig3_muf_distance.png   MUF vs one-hop distance (spherical vs flat Earth)
%   fig4_seasonal.png       seasonal foF2
%   fig5_sensitivity.png    foF2 depression implied by NmF2 depression
%
% NOTE: figures in the manuscript were produced by a numerically identical
% Python implementation of this script (MATLAB was not available when the
% revision was prepared).  Run this file in MATLAB and compare the printed
% summary with Table 1 before submission.
% -------------------------------------------------------------------------

clear; clc; close all;

%% ---------------- Parameters ---------------------------------------------
P.lat      = 45;      % geographic latitude of sub-ionospheric point (deg N)
P.doy      = 80;      % day of year (equinox)
P.tau      = 4;       % effective F2 loss time constant, 1/beta (h)   [illustrative]
P.eps      = 0.08;    % night-time production floor, fraction of noon scale [illustrative]
P.H        = 60;      % Chapman scale height (km)
P.dvirt    = 40;      % virtual-height offset h'-hm (km)              [illustrative]
P.stormfac = 0.55;    % prescribed Nm multiplier in the storm case (45% depression)
P.F_low    = 70;   P.F_high  = 200;       % F10.7 anchors (sfu)
P.Nm_low   = 8e11; P.Nm_high = 2.4e12;    % Nm0 at the anchors (m^-3)  [illustrative]
P.hm_low   = 280;  P.hm_high = 300;       % hmF2 at the anchors (km)   [illustrative]
P.dhm_down = -20;  P.dhm_up  = +30;       % storm-time hmF2 shifts (km)
P.d_fixed  = 2000;                        % fixed path length (km)
R_E        = 6371;                        % Earth radius (km)
dt         = 0.25;                        % time step (h)

Nm0_of_F = @(F) P.Nm_low + (P.Nm_high-P.Nm_low)*(F-P.F_low)/(P.F_high-P.F_low);
hm_of_F  = @(F) P.hm_low + (P.hm_high-P.hm_low)*(F-P.F_low)/(P.F_high-P.F_low);
foF2     = @(N) 8.98e-6*sqrt(N);          % MHz, N in m^-3

hours = 0:dt:24;

%% ---------------- Solar zenith angle -------------------------------------
cos_chi = @(doy,h) sind(P.lat)*sind(23.44*sind(360*(284+doy)/365)) + ...
                   cosd(P.lat)*cosd(23.44*sind(360*(284+doy)/365)).*cosd(15*(h-12));

%% ---------------- Peak density from continuity equation --------------------
%   dN/dt = q(t) - beta*N,   q(t) = beta*Nm0*( max(cos chi,0) + eps )
% Integrated exactly over each step (q constant at the step midpoint) and
% iterated until the daily cycle is periodic.
Nm_t = @(Nm0, doy) integrate_continuity(Nm0, doy, P, dt, cos_chi);

Nm_low_q   = Nm_t(Nm0_of_F(P.F_low),  P.doy);
Nm_high_q  = Nm_t(Nm0_of_F(P.F_high), P.doy);
Nm_high_s  = Nm_high_q * P.stormfac;

fo_low   = foF2(Nm_low_q);
fo_high  = foF2(Nm_high_q);
fo_storm = foF2(Nm_high_s);

hmL = hm_of_F(P.F_low);  hmH = hm_of_F(P.F_high);
hmD = hmH + P.dhm_down;  hmU = hmH + P.dhm_up;

%% ---------------- Spherical-Earth single-hop secant factor ------------------
% Mirror at virtual height hv; half-angle phi = d/(2 R).  Elevation beta:
%   tan(beta) = (cos(phi) - R/(R+hv)) / sin(phi);   sin(theta) = R cos(beta)/(R+hv)
sec_sph  = @(d,hv) 1 ./ sqrt(1 - ( R_E/(R_E+hv) .* cos(atan( (cos(d/(2*R_E)) - R_E/(R_E+hv)) ./ sin(d/(2*R_E)) )) ).^2 );
sec_flat = @(d,h)  sqrt(1 + (d/2/h).^2);          % previous (flat-Earth) version
MUF      = @(fo,d,hm) fo .* sec_sph(d, hm + P.dvirt);

[~, i12] = min(abs(hours-12));

MUF_low_t  = MUF(fo_low,   P.d_fixed, hmL);
MUF_q_t    = MUF(fo_high,  P.d_fixed, hmH);
MUF_down_t = MUF(fo_storm, P.d_fixed, hmD);
MUF_up_t   = MUF(fo_storm, P.d_fixed, hmU);

%% ---------------- Figure 1: diurnal foF2 and MUF ----------------------------
figure('Color','w','Position',[100 100 950 400]);
subplot(1,2,1);
plot(hours,fo_low,'b-','LineWidth',1.6); hold on;
plot(hours,fo_high,'r-','LineWidth',1.6);
plot(hours,fo_storm,'r--','LineWidth',1.6);
grid on; xlim([0 24]); xticks(0:4:24);
xlabel('Local solar time (h)'); ylabel('foF2 (MHz)');
title('(a) Critical frequency foF2');
legend('Quiet, low activity (F10.7 = 70)','Quiet, high activity (F10.7 = 200)', ...
       'Prescribed storm, high activity','Location','southoutside');
subplot(1,2,2);
plot(hours,MUF_q_t,'k-','LineWidth',1.6); hold on;
plot(hours,MUF_down_t,'k--','LineWidth',1.6);
plot(hours,MUF_up_t,':','Color',[0.45 0.45 0.45],'LineWidth',2);
yline(30,'-','30 MHz (top of HF band)','Color',[0.5 0.5 0.5]);
grid on; xlim([0 24]); xticks(0:4:24);
xlabel('Local solar time (h)'); ylabel('MUF (MHz)');
title(sprintf('(b) MUF, %d km single hop',P.d_fixed));
legend(sprintf('Quiet (hm = %d km)',hmH),'Storm, hm lowered by 20 km', ...
       'Storm, hm raised by 30 km','Location','southoutside');
sgtitle(sprintf('Lat %d N, equinox (day %d), F2 layer, continuity-equation model',P.lat,P.doy));
saveas(gcf,'fig1_diurnal.png');

%% ---------------- Figure 2: Chapman-alpha profiles --------------------------
heights = 100:1:500;
chapman_alpha = @(h,Nm,hm) Nm .* exp( 0.5*(1 - (h-hm)/P.H - exp(-(h-hm)/P.H)) );
Nnoon = Nm_high_q(i12); Nmid = Nm_high_q(1);
figure('Color','w','Position',[100 100 520 440]);
plot(chapman_alpha(heights,Nnoon,hmH)/1e11,heights,'r-','LineWidth',1.6); hold on;
plot(chapman_alpha(heights,Nnoon*P.stormfac,hmD)/1e11,heights,'r--','LineWidth',1.6);
plot(chapman_alpha(heights,Nnoon*P.stormfac,hmU)/1e11,heights,'r:','LineWidth',2);
plot(chapman_alpha(heights,Nmid,hmH)/1e11,heights,'b-','LineWidth',1.6);
grid on; xlabel('Electron density N_e (10^{11} m^{-3})'); ylabel('Height (km)');
legend(sprintf('Noon, quiet (hm = %d km)',hmH), ...
       sprintf('Noon, storm, hm %d km',hmD), sprintf('Noon, storm, hm %d km',hmU), ...
       'Midnight, quiet','Location','northeast');
title('Chapman-\alpha profiles (F10.7 = 200)');
saveas(gcf,'fig2_profiles.png');

%% ---------------- Figure 3: MUF vs distance ----------------------------------
d_range = 100:50:4000;
figure('Color','w','Position',[100 100 600 400]);
plot(d_range, fo_high(i12)*sec_flat(d_range,hmH),'--','Color',[0.55 0.55 0.55]); hold on;
plot(d_range, fo_high(i12)*sec_sph(d_range,hmH+P.dvirt),'m-','LineWidth',1.8);
yline(30,'-','30 MHz','Color',[0.5 0.5 0.5]);
grid on; ylim([0 80]); xlim([0 4000]);
xlabel('Ground distance, one hop (km)'); ylabel('MUF (MHz)');
legend('Flat Earth, true hm (previous version)','Spherical Earth, virtual height hm + 40 km','Location','northwest');
title(sprintf('MUF vs distance, noon foF2 = %.1f MHz',fo_high(i12)));
saveas(gcf,'fig3_muf_distance.png');

%% ---------------- Figure 4: seasonal foF2 --------------------------------------
doys = [80 172 355];
labs = {'Equinox (day 80)','June solstice (day 172)','December solstice (day 355)'};
cols = {[0 0.6 0],[0.75 0.22 0.17],[0.12 0.37 0.66]};
figure('Color','w','Position',[100 100 620 400]); hold on;
fo_seas = zeros(numel(doys),numel(hours));
for k = 1:numel(doys)
    fo_seas(k,:) = foF2(Nm_t(Nm0_of_F(P.F_high),doys(k)));
    plot(hours,fo_seas(k,:),'Color',cols{k},'LineWidth',1.6);
end
grid on; xlim([0 24]); xticks(0:4:24);
xlabel('Local solar time (h)'); ylabel('foF2 (MHz)'); legend(labs,'Location','best');
title(sprintf('Seasonal foF2, %d N, quiet, F10.7 = 200',P.lat));
saveas(gcf,'fig4_seasonal.png');

%% ---------------- Figure 5: foF2 depression implied by NmF2 depression -------
fac = linspace(0.02,1,99);
figure('Color','w','Position',[100 100 600 400]);
plot(100*(1-fac), 100*(1-sqrt(fac)),'k-','LineWidth',1.6); hold on;
pts = [45 70 95 98];
plot(pts,100*(1-sqrt(1-pts/100)),'o','MarkerFaceColor','b');
grid on; xlabel('Peak-density (NmF2) depression (%)'); ylabel('Equivalent foF2 depression (%)');
title('foF2 depression implied by a given NmF2 depression');
text(47,22,'45%: prescribed here','FontSize',8);
text(72,40,'70%: TEC (not NmF2)','FontSize',8);
text(60,92,'95%: factor 20 (Themens)','FontSize',8);
text(62,100,'98%: Chen et al.','FontSize',8);
saveas(gcf,'fig5_sensitivity.png');

%% ---------------- Summary printed to console -------------------------------------
fprintf('--- Summary (lat %d N, day %d) ---\n',P.lat,P.doy);
fprintf('Nm0: low %.2e, high %.2e m^-3 ; hmF2: low %d, high %d km\n',Nm0_of_F(P.F_low),Nm0_of_F(P.F_high),hmL,hmH);
fprintf('foF2 at 12 LT : low %.2f, high %.2f, storm %.2f MHz\n',fo_low(i12),fo_high(i12),fo_storm(i12));
[pk,ip] = max(fo_high);
fprintf('foF2 daily max (high): %.2f MHz at %.2f LT\n',pk,hours(ip));
fprintf('foF2 daily min (high): %.2f MHz ; (low) %.2f MHz\n',min(fo_high),min(fo_low));
fprintf('foF2 depression at 12 LT (storm): %.1f %%  (Nm depression %.0f %%)\n', ...
        100*(1-fo_storm(i12)/fo_high(i12)), 100*(1-P.stormfac));
fprintf('sec(theta), %d km: quiet %.3f, hm-20 %.3f, hm+30 %.3f ; flat-Earth %.3f\n', P.d_fixed, ...
        sec_sph(P.d_fixed,hmH+P.dvirt), sec_sph(P.d_fixed,hmD+P.dvirt), sec_sph(P.d_fixed,hmU+P.dvirt), sec_flat(P.d_fixed,hmH));
fprintf('MUF %d km at 12 LT: low %.2f, quiet %.2f, storm(hm-20) %.2f, storm(hm+30) %.2f MHz\n', ...
        P.d_fixed, MUF_low_t(i12), MUF_q_t(i12), MUF_down_t(i12), MUF_up_t(i12));
fprintf('MUF depression at 12 LT: hm-20 %.1f %%, hm+30 %.1f %%\n', ...
        100*(1-MUF_down_t(i12)/MUF_q_t(i12)), 100*(1-MUF_up_t(i12)/MUF_q_t(i12)));
fprintf('Seasonal foF2 at 12 LT: equinox %.2f, June %.2f, December %.2f MHz\n', ...
        fo_seas(1,i12), fo_seas(2,i12), fo_seas(3,i12));

%% ---------------- Optional validation block (R1 #8, R2 #1, #7) ---------------------
% Put a CSV named 'validation_foF2.csv' next to this script with two columns
% (no header): local solar time in hours, reference foF2 in MHz (IRI-2020
% output or hourly-median ionosonde foF2 for the same site, day/month and
% F10.7).  Set 'valid_case' to the simulated curve that corresponds to it.
valid_file = 'validation_foF2.csv';
valid_case = fo_high;                  % fo_low, fo_high or a seasonal curve
if exist(valid_file,'file')
    V   = readmatrix(valid_file);
    sim = interp1(hours, valid_case, V(:,1), 'linear');
    err = sim - V(:,2);
    fprintf('\nValidation against %s (N = %d points)\n', valid_file, numel(err));
    fprintf('  bias = %+.2f MHz, RMSE = %.2f MHz, MAE = %.2f MHz\n', mean(err), sqrt(mean(err.^2)), mean(abs(err)));
    c = corrcoef(sim, V(:,2));
    fprintf('  Pearson r = %.3f, peak-time offset = %+.2f h\n', c(1,2), ...
        hours(find(valid_case==max(valid_case),1)) - V(find(V(:,2)==max(V(:,2)),1),1));
else
    fprintf('\n(no %s found: validation block skipped)\n', valid_file);
end

%% ---------------- Local function ------------------------------------------------------
function N = integrate_continuity(Nm0, doy, P, dt, cos_chi)
    beta = 1/P.tau;
    a    = exp(-beta*dt);
    hh   = (0:dt:24-dt) + dt/2;                         % step midpoints
    q    = Nm0 * (max(cos_chi(doy,hh),0) + P.eps);      % q/beta
    Ncur = Nm0 * P.eps;
    Nser = zeros(1,numel(hh));
    for it = 1:20                                       % spin up to a periodic daily cycle
        for k = 1:numel(hh)
            Nser(k) = Ncur;
            Ncur    = Ncur*a + q(k)*(1-a);
        end
    end
    N = [Nser Nser(1)];                                 % value at 0:dt:24 h
end
