% Compute Vs for connected vs unconnected fracture networks
% Original code by Nicolas D. Barbosa (2025)
% Using parameters from Savard et al. (Table S1) for URG crystalline basement
% Based on Guo et al. (2017) methodology


clear all; close all
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%         INPUT PARAMETERS        %%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% Rock physical properties
% Input parameters from Savard et al. (Table S1) for URG crystalline basement
% Based on E = 65 GPa (Ziegler & Valley 2021) and nu = 0.22 (typical granite)
% mu = E/(2*(1+nu)) = 26.64 GPa
% K = E/(3*(1-2*nu)) = 38.69 GPa
mum_b = 26.64e9;   % Background shear modulus [Pa]
kb_b = 38.69e9;    % Background drained bulk modulus [Pa]
ks_b = 45e9;       % Grain bulk modulus [Pa] (Quiroga 2022)
phi_b = 0.01;      % Background porosity (typical crystalline basement)
vol_f = 1e-3;      % Fracture volume fraction (Quiroga 2022)
rhos_b = 2.65e3;   % Grain density [kg/m^3] (quartz-feldspar average)

% Fluid properties at reservoir conditions (~180C) estimated using Batzle & Wang (1992)
kf_b = 2.3e9;     % Fluid bulk modulus [Pa]
rhof_b = 1.07e3;  % Fluid density [kg/m^3]

rob_avg = phi_b*rhof_b + (1 - phi_b)*rhos_b;    % Bulk density

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Obtaining the 3D stiffness tensor
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%% 1) Compute auxiliar parameters
L_b = kb_b + 4*mum_b/3;             % Background drained P-wave modulus
alfa_b = 1-kb_b./ks_b;            % Background Biot parameter
kav_b = 1./((alfa_b-phi_b)./ks_b+phi_b./kf_b); % Background Biot parameter
C_b = L_b + alfa_b.^2.*kav_b;     % Background undrained P-wave modulus
kb_b_sat = kb_b + alfa_b^2*kav_b;   % Background saturated bulk modulus

gammab = mum_b/L_b;                   % Background auxiliar parameter
Eb = (3-4*gammab)/(1-gammab)*mum_b;   % Background Young modulus
nub = (1/2-gammab)/(1-gammab);        % Background Poisson ratio

nub_sat = (3 * kb_b_sat - 2 * mum_b)/2/(3 * kb_b_sat + mum_b);
Eb_sat = (9 * kb_b_sat * mum_b)/(3 * kb_b_sat + mum_b);


% Compliance matrix of dry background in 3D (Brajanovski 2005)
Sb3d_dry = [1/Eb -nub/Eb -nub/Eb 0 0 0;
    -nub/Eb 1/Eb -nub/Eb 0 0 0;
    -nub/Eb -nub/Eb 1/Eb 0 0 0;
    0 0 0 1/mum_b 0 0;
    0 0 0 0 1/mum_b 0;
    0 0 0 0 0 1/mum_b];

% Stiffness matrix of isotropic saturated background (Gassmann)
Cb=[C_b C_b-2*mum_b C_b-2*mum_b 0 0 0;
    C_b-2*mum_b C_b C_b-2*mum_b 0 0 0;
    C_b-2*mum_b C_b-2*mum_b C_b 0 0 0;
    0 0 0 mum_b 0 0;
    0 0 0 0 mum_b 0;
    0 0 0 0 0 mum_b];
% Corresponding compliance matrix
Sb=inv(Cb);

%% 2) Stiffness matrix of the fractured rock !!! Use something that makes sense for the scale of fracs

% Assume very simple geometry: orthogonal set of fractures with same
% props for both intersecting sets
Z11_dry = 2e-11;    % This could represent 10 m - 100 m long fractures (longer --> more compliant) 
Z22_dry = Z11_dry;
Z33_dry = 0;
Z12_dry = 0;
Z13_dry = 0;
Z23_dry = 0;
Z44_dry = Z11_dry;    % Set similat to normal compliance but it can be different
Z55_dry = Z44_dry;
Z66_dry = 2*Z44_dry;

% Dry fractures compliances (from literature)
Sf3d_dry_frac=[Z11_dry Z12_dry Z13_dry 0 0 0;
    Z12_dry Z22_dry Z23_dry 0 0 0;
    Z13_dry Z23_dry Z33_dry 0 0 0;
    0 0 0 Z44_dry 0 0;
    0 0 0 0 Z55_dry 0;
    0 0 0 0 0 Z66_dry];

%% 3) Low frequency limit coefficients based on LST + Gassmann

% LST representation of the compliance matrix of the medium under dry cond.
S3d_LST_dry = Sb3d_dry + Sf3d_dry_frac;

% Stiffness matrix of the medium in dry conditions.
C3d_LST_dry = inv(S3d_LST_dry);

% Low frequency limits LFL:
% Use Gassmann's equations to get the fluid saturated stiffness matrix in

alfa1_gas_LST=1-(C3d_LST_dry(1,1)+C3d_LST_dry(1,2)+C3d_LST_dry(1,3))/3/ks_b;
alfa2_gas_LST=1-(C3d_LST_dry(2,1)+C3d_LST_dry(2,2)+C3d_LST_dry(2,3))/3/ks_b;
alfa3_gas_LST=1-(C3d_LST_dry(3,1)+C3d_LST_dry(3,2)+C3d_LST_dry(3,3))/3/ks_b;
alfa4_gas=0;alfa5_gas=0;alfa6_gas=0;
alfa_gas_LST=[alfa1_gas_LST,alfa2_gas_LST,alfa3_gas_LST,alfa4_gas,alfa5_gas,alfa6_gas];

k_star_gas_LST=1/9*sum(sum(C3d_LST_dry(1:3,1:3)));
M_gas_LST=ks_b/((1-k_star_gas_LST/ks_b)-(phi_b + vol_f)*(1-ks_b/kf_b));

% Stiffness elements in the LF limit:
 for ig=1:6
    for jg=1:6
        cb3d_gas_LST_3D(ig,jg)=C3d_LST_dry(ig,jg)+alfa_gas_LST(ig)*alfa_gas_LST(jg)*M_gas_LST;
    end
 end
s3d_LF_LST=inv(cb3d_gas_LST_3D);  % compute compliance matrix. 
 
%% 4) Plateau frequencies PF (relevant for passive methods!):
% Now I compute the intermediate frequency limit as dry fractures +
% undrained background + Gassmann on fractures only
S3d_LST_dry1 = Sb + Sf3d_dry_frac;  % compliance matrix
C3d_LST_dry1 = inv(S3d_LST_dry1); % stiffness matrix

% Use Gassmann's equations to saturate (only) the fractures
alfa1_gas_LST=1-(C3d_LST_dry1(1,1)+C3d_LST_dry1(1,2)+C3d_LST_dry1(1,3))/3/kb_b_sat;
alfa2_gas_LST=1-(C3d_LST_dry1(2,1)+C3d_LST_dry1(2,2)+C3d_LST_dry1(2,3))/3/kb_b_sat;
alfa3_gas_LST=1-(C3d_LST_dry1(3,1)+C3d_LST_dry1(3,2)+C3d_LST_dry1(3,3))/3/kb_b_sat;
alfa4_gas=0;alfa5_gas=0;alfa6_gas=0;
alfa_gas_LST=[alfa1_gas_LST,alfa2_gas_LST,alfa3_gas_LST,alfa4_gas,alfa5_gas,alfa6_gas];

k_star_gas_LST=1/9*sum(sum(C3d_LST_dry1(1:3,1:3)));
M_gas_LST=kb_b_sat/((1-k_star_gas_LST/kb_b_sat)- vol_f*(1-kb_b_sat/kf_b));

% Stiffness matrix in the HF limit:
 for ig=1:6
    for jg=1:6
        c3d_PF_LST(ig,jg)=C3d_LST_dry1(ig,jg)+alfa_gas_LST(ig)*alfa_gas_LST(jg)*M_gas_LST;
    end
 end
 s3d_PF_LST=inv(c3d_PF_LST); % compute compliance matrix.

%% 5) Stiffness matrix of the fractured rock saturated (High frequency limit)

% Guo et al., 2017 Eq (33-36)
deltan1 = C_b * Z11_dry / (1 + C_b * Z11_dry);
Z11_sat = Z11_dry / (1 + kf_b * deltan1 / (C_b * vol_f * (1 - deltan1)) * (1/(1 - kf_b/kb_b_sat)));

Z22_sat = Z11_sat;
Z33_sat = 0;
Z12_sat = 0;
Z13_sat = 0;
Z23_sat = 0;
Z44_sat = Z44_dry;
Z55_sat = Z55_dry;
Z66_sat = Z66_dry;

% Dry fractures compliances (from literature)
Sf3d_sat_frac=[Z11_sat Z12_sat Z13_sat 0 0 0;
    Z12_sat Z22_sat Z23_sat 0 0 0;
    Z13_sat Z23_sat Z33_sat 0 0 0;
    0 0 0 Z44_sat 0 0;
    0 0 0 0 Z55_sat 0;
    0 0 0 0 0 Z66_sat];

S3d_LST_sat = Sb + Sf3d_sat_frac;  % compliance matrix
c3d_HF_LST = inv(S3d_LST_sat);

%% Wavenumber computation (Assume 2D propagation where fractures are perpendicular to
% propagation plane)
frec_vec = [1e-6 1 1e6];   % THis is just generic to plot LF, PF, HG limits

C11 = [cb3d_gas_LST_3D(1,1) c3d_PF_LST(1,1) c3d_HF_LST(1,1)];
C16 = [cb3d_gas_LST_3D(1,6) c3d_PF_LST(1,6) c3d_HF_LST(1,6)];
C26 = [cb3d_gas_LST_3D(2,6) c3d_PF_LST(2,6) c3d_HF_LST(2,6)];
C22 = [cb3d_gas_LST_3D(2,2) c3d_PF_LST(2,2) c3d_HF_LST(2,2)];
C12 = [cb3d_gas_LST_3D(1,2) c3d_PF_LST(1,2) c3d_HF_LST(1,2)];
C66 = [cb3d_gas_LST_3D(6,6) c3d_PF_LST(6,6) c3d_HF_LST(6,6)];

theta_vec=[0 45 90]*pi/180; % theta vector (incidence angle)

% Initialize
v_p_anis=[];v_sv_anis=[];q_p_anis=[];q_sv_anis=[];
for ifrec=1:length(frec_vec)
omega= frec_vec(ifrec)*2*pi; % angular frequency
    
for itheta=1:length(theta_vec)
theta1=theta_vec(itheta);

P=[];Q=[];R=[];ec1=[];ec2=[];ec3=[];k1=[];k2=[];aux=[]; % Initialize

% Solve Wavenumbers for viscoelastic medium
P=C11(ifrec)*sin(theta1)^2 + 2*C16(ifrec)*sin(theta1)*cos(theta1) +  C66(ifrec)*cos(theta1)^2;
Q=2*C26(ifrec)*sin(theta1)*cos(theta1) + C66(ifrec)*sin(theta1)^2 +  C22(ifrec)*cos(theta1)^2;
R=(C12(ifrec)+C66(ifrec))*sin(theta1)*cos(theta1) + C16(ifrec)*sin(theta1)^2 +  C26(ifrec)*cos(theta1)^2; 

ec1=(P*Q-R^2);
ec2=-omega^2*rob_avg*(P+Q);
ec3=omega^4*rob_avg^2;

ecuacion=[ec1 0 ec2 0 ec3];
k=roots(ecuacion);

new_ks = []; k_fis_pos=[];
num=1;
for ik=1:length(k)
    if  real(k(ik))>=0 %&& imag(k(ik))<0
        k_fis_pos(num)=k(ik);
        num=num+1;
    end
end

% To check physically possible solutions
v_fis_pos=omega./real(k_fis_pos);
q_fis_pos=-2*imag(k_fis_pos)./real(k_fis_pos);

[valmax,indmax]= min(real(k_fis_pos));%max(v_fis_pos);
%P-wavenumber and corresponding velocity and attenuation
k_p_anis(itheta,ifrec)=k_fis_pos(indmax);
v_p_anis(itheta,ifrec)=omega./real(k_p_anis(itheta,ifrec));
q_p_anis(itheta,ifrec)=-imag(k_p_anis(itheta,ifrec).^2)./real(k_p_anis(itheta,ifrec).^2);
new_ks= k_fis_pos;
new_ks(indmax) = [];


if size(new_ks)==1

    %S-wavenumber and corresponding velocity and attenuation
    k_sv_anis(itheta,ifrec)=new_ks;
    v_sv_anis(itheta,ifrec)=omega./real(k_sv_anis(itheta,ifrec));
    q_sv_anis(itheta,ifrec)=-imag(k_sv_anis(itheta,ifrec).^2)./real(k_sv_anis(itheta,ifrec).^2);

end


end
end

%% Plot of Cij coefficients

figure(31); %verifico que las compliances calculadas y ajustadas sean iguales
% set(31,'Units','inches','Position',[10 10 10 20],'PaperPositionMode','auto');

semilogx(frec_vec,real(C11),'*b',frec_vec,real(C12),'g',...);xlim([1e-3 1e7]);%ylim([1 2e7])
    frec_vec,real(C22),'r',frec_vec,real(C66),'m','LineWidth',3);%xlim([1e-5 1e2]);%ylim([0 0.3])
legend('C11   ','C12   ','C22 ','C66   ','Interpreter','Latex');
xlabel('Frequency (Hz)   ','fontsize',30,'color','k','BackgroundColor','None','Interpreter','Latex');
ylabel('$\Re{(C_{ij})} $  ','fontsize',30,'color','k','BackgroundColor','None','Interpreter','Latex');
set(gca, 'fontsize', 30);grid on;
% close(31)
% print('Cij_vs_freq', '-dpng', '-r300'); %<-Save as PNG with 300 DPI


%% Plot of Vs 45 deg

figure(32); %verifico que las compliances calculadas y ajustadas sean iguales
set(32,'Units','inches','Position',[-20 0 15 7.5],'PaperPositionMode','auto');

subplot 121
semilogx(frec_vec,v_sv_anis(2,:),'-*b','LineWidth',3);
legend('Vs 45 deg   ');
xlabel('Frequency (Hz)   ','fontsize',30,'color','k','BackgroundColor','None' );
ylabel('Velocity (m/s)  ','fontsize',30,'color','k','BackgroundColor','None' );
set(gca, 'fontsize', 30);grid on;

subplot 122
semilogx(frec_vec,v_p_anis(2,:),'-*b','LineWidth',3);
legend('Vp 45 deg   ');
xlabel('Frequency (Hz)   ','fontsize',30,'color','k','BackgroundColor','None' );
ylabel('Velocity (m/s)  ','fontsize',30,'color','k','BackgroundColor','None' );
set(gca, 'fontsize', 30);grid on;

% close(32)
% print('Vs_vs_freq', '-dpng', '-r300'); %<-Save as PNG with 300 DPI
