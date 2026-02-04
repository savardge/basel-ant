%% format_picks_for_inversion.m - Format Dispersion Picks for Inversion
%
% Reads group velocity picks from PICK_CELL structure, extracts measurements
% for each period, and creates data vectors (TAU = travel time) and kernels
% (G matrix) for the Tarantola-Valette inversion.
%
% Part of the vg-map-inversion workflow for 2D group velocity tomography.
%
% Originally written by Thomas Planes (2019)
% Modified by Genevieve Savard (2021-2023)
%
% INPUTS (configure below):
%   datadir  - Path to data directory containing picks/ and grid/ subdirs
%   comp     - Component (e.g., 'ZZ', 'TT')
%   Tc_list  - List of periods to process [s]
%
% REQUIRED FILES:
%   [datadir]/picks/pick_cell_*.mat - Dispersion picks (PICK_CELL structure)
%   [datadir]/dist_stat.mat         - Station distances
%   [datadir]/grid/kernel.mat       - Ray path kernel matrix
%
% OUTPUTS:
%   [datadir]/vg-maps/data_kern_[comp]/data_and_kern_T*.mat - One file per period
%
% =========================================================================

function [] = format_picks_for_inversion()

% --- USER CONFIGURATION ---
comp = 'TT';
datadir = '../../data-hautesorne/run0_best300';
Tc_list = 2.0:0.5:6.0;
% --------------------------

output_path=[datadir, '/vg-maps/data_kern_' comp '/'];
if ~exist(output_path,'dir')
    mkdir(output_path);
end

pickfile = [datadir, '/picks/pick_cell_sym_ZZ_pws_score0.7_lambda1.5_SNR5.0_mul2_T' sprintf("%4.1f", Tc) '.mat']
% pickfile = [datadir '/picks/all_picks_' comp '_lamb1.5_mul2.mat']
% pickfile = [datadir '/picks/all_picks_' comp '.mat']
disp(['Reading pick file: ' pickfile])
load(pickfile, 'PICK_CELL')

load([datadir '/dist_stat.mat'], 'DIST_mat', 'stat_list', 'net_list')
nb_stat = length(stat_list);
nb_cpl = nb_stat*(nb_stat-1)/2;


kernel_file = [datadir '/grid/kernel.mat']
load(kernel_file, 'G_mat')
G_template = G_mat;
clear G_mat;

% figure(1); set(gcf,'color','w'); clf; 

for ind_Tc=1:length(Tc_list)
    
    G_mat=G_template;
    
    Tc = Tc_list(ind_Tc);
    disp(['Period = ', num2str(Tc)])
    TAU = zeros(nb_cpl,1);
    V_dat = zeros(nb_cpl,1);
    bool_nodata = zeros(nb_cpl,1);
    
    cpl = 0;
    
    for ss = 1:nb_stat-1
        for rr = ss+1:nb_stat
            
            cpl = cpl+1;
            ssta = stat_list{ss};
            snet = net_list{ss};
            skey = [snet '_' ssta];
            rsta = stat_list{rr};
            rnet = net_list{rr};
            rkey = [rnet '_' rsta];
            try
                tutu = getfield(PICK_CELL,skey,rkey);
            catch
                bool_nodata(cpl) = 1;
                continue
            end
            tutu = tutu';
%             tutu=PICK_CELL{ss,rr};
            
            if ~isempty(tutu)
                
                T_list = tutu(:,1); V_list = tutu(:,2)/1000;  % need km
                %ind = find(T_list==Tc); %strict equality does not work
                ind = find(abs(T_list-Tc)<0.01);
                
                if ~isempty(ind)
                    TAU(cpl) = DIST_mat(ss,rr)/V_list(ind);
                    V_dat(cpl) = V_list(ind);
%                     disp([num2str(cpl) ': ' num2str(ss) '-' num2str(rr) ' keep: ' num2str(TAU(cpl))])
                else
                    bool_nodata(cpl) = 1;
%                     disp([num2str(cpl) ': ' num2str(ss) '-' num2str(rr) ' reject'])
                end
            else
                bool_nodata(cpl) = 1;
%                 disp([num2str(cpl) ': ' num2str(ss) '-' num2str(rr) ' reject'])
            end
        end
    end
        
    TAU0 = TAU;
    list_exclude = find(logical(bool_nodata));
    G_mat(list_exclude,:) = [];
    TAU(list_exclude) = [];
    V_dat(list_exclude) = [];
    
    v_moy = mean(V_dat);

%     gm = gmm_cluster(V_dat);
    figure(1); clf;
    hist(V_dat*1000,50); hold on
    h = vline(v_moy*1000);
    set(h, 'linewidth',2)
    title(['Period: ', num2str(Tc), ' s.'])
%     xlim([0.5 4])
%     subplot(length(Tc_list),1,ind_Tc); hold on
%     histogram(V_dat*1000,50, 'Normalization', 'pdf')
%     v = (1:0.01:4)';
%     plot(v,pdf(gm,v), 'LineWidth',2, 'Color','k')
%     plot(v, pdf('Normal',v,gm.mu(1),sqrt(gm.Sigma(1)))*gm.ComponentProportion(1), 'Color','r')
%     plot(v, pdf('Normal',v,gm.mu(2),sqrt(gm.Sigma(2)))*gm.ComponentProportion(2), 'Color','b')          
%     h = vline(v_moy);
%     set(h, 'linewidth',2)
%     title(['Period: ', num2str(Tc), ' s.'])
%     xlim([1.0 4.5])

    pause(0.1)

    fname = [output_path 'data_and_kern_T' sprintf('%3.1f',Tc) '_' comp '.mat']
    save(fname, 'TAU', 'G_mat', 'bool_nodata', 'v_moy', 'Tc');
    
    clear TAU G_mat bool_nodata v_moy Tc
    
end


