%% make_kernel_ray_lines.m - Build Ray Path Kernel Matrix
%
% Constructs the G matrix for the Tarantola-Valette inversion by tracing
% straight-line ray paths between all station pairs and computing the
% distance traveled in each grid cell.
%
% Part of the vg-map-inversion workflow for 2D group velocity tomography.
%
% Originally written by Thomas Planes (2019)
% Modified by Genevieve Savard (2021-2023)
%
% REQUIRED FILES:
%   stat_grid.mat - Station and grid coordinates (from inputs/)
%
% OUTPUTS:
%   kernel.mat containing:
%     G_mat   - Kernel matrix (N_rays x N_cells) [km]
%     dx_grid, dy_grid - Grid cell dimensions [km]
%     X_GRID, Y_GRID   - Grid coordinate meshes
%     x_stat, y_stat   - Station coordinates [km]
%
% NOTE: This script produces the large kernel.mat file (~2 GB for dense
% networks). Only needs to be run once per grid/station configuration.
%
% =========================================================================

clear all; close all;
clc

%% USER CONFIGURATION
data_path = '../../data-aargau/run3_dcV2_mul2_g500m';

load([data_path '/grid/stat_grid.mat'],'x_stat','y_stat','x_grid','y_grid','X_GRID','Y_GRID','dx_grid','dy_grid');
nb_stat = length(x_stat);
nb_cell = numel(X_GRID);
nb_ray = nb_stat*(nb_stat-1)/2;

ray_mat = cell(nb_stat,nb_stat);
dl = 0.01;  %50m

% plot(x_stat,y_stat,'vr');
% hold on
% plot(X_GRID,Y_GRID,'+k');
% axis equal


for s1 = 1:nb_stat-1
    for s2 = s1+1:nb_stat

        delta_x = x_stat(s2)-x_stat(s1);
        delta_y = y_stat(s2)-y_stat(s1);
        dist = sqrt(delta_x^2+delta_y^2);
                
        ux_ray = delta_x/dist; uy_ray = delta_y/dist;
                
        ray_x = x_stat(s1)+(0:dl:dist)*ux_ray;
        ray_y = y_stat(s1)+(0:dl:dist)*uy_ray;
        
        ray_mat{s1,s2} = [ray_x' ray_y'];
        %plot(ray_x,ray_y,'.');
        
    end
end


%% construct kernel G
% G_ij = distance traveled by ray i in cell j

G_mat = zeros(nb_ray,nb_cell);
IND_LIN_GRID = reshape(1:numel(X_GRID),[length(x_grid), length(y_grid)]);
IND_S1 = zeros(nb_ray,1); % to retrieve station from ray index
IND_S2 = zeros(nb_ray,1);

ind_ray = 0;

for s1 = 1:nb_stat-1
    for s2 = s1+1:nb_stat
       
        ind_ray = ind_ray+1;
        IND_S1(ind_ray) = s1; IND_S2(ind_ray) = s2;  % to retrieve station from ray index
        
        x_ray_vec = ray_mat{s1,s2}(:,1); 
        y_ray_vec = ray_mat{s1,s2}(:,2);
        
        x_ind = floor((x_ray_vec-x_grid(1))/dx_grid)+1;    % x ind of cell it falls on (if always positive values?)
        y_ind = floor((y_ray_vec-y_grid(1))/dy_grid)+1;    % y ind of cell it falls on (if always positive values?)
        
        for rr = 1:length(x_ray_vec) % points along the ray
        
            G_mat(ind_ray,IND_LIN_GRID(x_ind(rr),y_ind(rr))) = G_mat(ind_ray,IND_LIN_GRID(x_ind(rr),y_ind(rr)))+dl;
            
        end
                
    end
end

%% plot kernel
% 
% x_plot = x_grid+dx_grid/2; y_plot = y_grid+dy_grid/2;
% figure('position',get(0,'screensize'))
% 
% for ray = 1:nb_ray
%     
%     s1 = IND_S1(ray); s2 = IND_S2(ray);
%     x_ray_vec = ray_mat{s1,s2}(:,1); y_ray_vec = ray_mat{s1,s2}(:,2);
%     
%     
%     G_slice = reshape(G_mat(ray,:),[length(x_grid), length(y_grid)]);
%     hold on
%     imagesc(x_plot,y_plot,G_slice');
%     hh = colorbar;
%     title(hh,'dist traveled in cell (km)');
%     colormap gray
%     caxis([0 sqrt(dx_grid^2+dy_grid^2)]);
%     plot(x_stat,y_stat,'vr','linewidth',1.5);
%     plot(x_stat(s1),y_stat(s1),'vg','linewidth',1.5);
%     plot(x_stat(s2),y_stat(s2),'vg','linewidth',1.5);
%     plot(x_ray_vec,y_ray_vec,'.');
%     plot(X_GRID,Y_GRID,'+b');
% %     axis([0 100 0 80])
%     axis equal
%     pause
%     xlabel('X (km)'); ylabel('Y (km)');
%     
% end

%%

save([data_path '/kernel.mat'],'G_mat','dx_grid', 'dy_grid', 'X_GRID', 'Y_GRID', 'x_grid', 'y_grid', 'x_stat', 'y_stat');











