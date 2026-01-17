clc;
clear;
close all;
fileu='J:\atlninowptc\uwnd.mon.mean.nc';
filev='J:\atlninowptc\vwnd.mon.mean.nc';
fileomega='J:\atlninowptc\omega.mon.mean.nc';

lat_pi=ncread(fileu,'lat');
lon_pi=ncread(fileu,'lon');
u=ncread(fileu,'uwnd');
v=ncread(filev,'vwnd');
omega=ncread(fileomega,'omega');
lev=ncread(fileomega,'level');
load('J:\atlninowptc\twokindsnino\caeaindex.mat');
load('J:\atlninowptc\twokindsnino\ninoindex.mat');
[lon_dim, lat_dim, ~,~] = size(u);
cani_2D=reshape(cani_1980,[12,45]);
eani_2D=reshape(eani_1980,[12,45]);
cani=mean(cani_2D(6:8,:),1);
eani=mean(eani_2D(6:8,:),1);
[lon,lat]=meshgrid(lon_pi,lat_pi);
ut=u(:,:,:,385:924);
vt=v(:,:,:,385:924);
omegat=omega(:,:,:,385:924);
clear u v humi rain omega
%% pressure
level1=3;               %%%%%%%%%%%%%%%%%%%%%850pha%%%%%%%%%%%%%%%%%%%%%%%%%
level2=4;                %%%%%%%%%%%%%%%%%%%%700pha%%%%%%%%%%%%%%%%%%%%%%%%%%
level3=10;             %%%%%%%%%%%%%%%%%%%%%200pha%%%%%%%%%%%%%%%%%%%%%%%%%

u_850=reshape(squeeze(ut(:,:,level1,:)),[144,73,12,45]);
v_850=reshape(squeeze(vt(:,:,level1,:)),[144,73,12,45]);
%% ========= -5~5°  =========
lat_band = find(lat_pi >= -5 & lat_pi <= 5);

u_eq = reshape(squeeze(nanmean(ut(:,lat_band,1:12,:),2)),[144,12,12,45]);      % lon × lev × time
omega1=reshape(squeeze(nanmean(omegat(:,lat_band,:,:),2)),[144,12,12,45]);

%% JJA
omega_jja=squeeze(nanmean(omega1(:,:,6:8,:),3));
u_eq_jja=squeeze(nanmean(u_eq(:,:,6:8,:),3));
%% ========= （Walker Streamfunction ψ） =========
%  Pa
lev = lev(:);  
if max(lev) < 2000
    lev = lev * 100;
end


[lev_sorted, idx] = sort(lev, "ascend");

g = 9.8;
psi = nan(size(u_eq_jja)); % lon × lev × year

for yy = 1:size(u_eq_jja,3)
    for ix = 1:length(lon_pi)


        u_sorted = squeeze(u_eq_jja(ix,:,yy));
        u_sorted = u_sorted(idx);

 
        psi(ix,:,yy) = -cumtrapz(lev_sorted, u_sorted) / g;
    end
end
psi=psi-nanmean(psi,3);

%% 
corr_omega_ca = zeros(size(omega_jja,1), size(omega_jja,2)); 
p_omega_ca = zeros(size(omega_jja,1), size(omega_jja,2));    

for i = 1:size(omega_jja,1)
    for j = 1:size(omega_jja,2)
       
        omega_jja_series = squeeze(omega_jja(i,j,:));

        if all(isnan(omega_jja_series))   
            corr_omega_ca(i,j) = NaN;
            p_omega_ca(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(omega_jja_series, cani',sst_jja_nino34, 'Rows','complete');
        corr_omega_ca(i,j) = R;
        p_omega_ca(i,j) = P;
        clear omega_jja_series
    end
end
corr_omega_ca_flip=flip(corr_omega_ca,2);
p_omega_ca_flip=flip(p_omega_ca,2);
%%
corr_u_eq_ca = zeros(size(u_eq_jja,1), size(u_eq_jja,2));  
p_u_eq_ca = zeros(size(u_eq_jja,1), size(u_eq_jja,2));    
%% 
for i = 1:size(u_eq_jja,1)
    for j = 1:size(u_eq_jja,2)

        u_eq_jja_series = squeeze(u_eq_jja(i,j,:));

        if all(isnan(u_eq_jja_series))   
            corr_u_eq_ca(i,j) = NaN;
            p_u_eq_ca(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(u_eq_jja_series, cani',sst_jja_nino34, 'Rows','complete');
        corr_u_eq_ca(i,j) = R;
        p_u_eq_ca(i,j) = P;
        clear u_eq_jja_series
    end
end
corr_u_eq_ca_flip=flip(corr_u_eq_ca,2);
p_u_eq_ca_flip=flip(p_u_eq_ca,2);


%% psi
corr_psi_ca = zeros(size(psi,1), size(psi,2)); 
p_psi_ca = zeros(size(psi,1), size(psi,2));    

for i = 1:size(psi,1)
    for j = 1:size(psi,2)
    
        psi_series = squeeze(psi(i,j,:));
 
        if all(isnan(psi_series)) 
            corr_psi_ca(i,j) = NaN;
            p_psi_ca(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(psi_series, cani',sst_jja_nino34, 'Rows','complete');
        corr_psi_ca(i,j) = R;
        p_psi_ca(i,j) = P;
        clear psi_series
    end
end


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%EANI%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

corr_omega_ea = zeros(size(omega_jja,1), size(omega_jja,2));  
p_omega_ea = zeros(size(omega_jja,1), size(omega_jja,2));    

for i = 1:size(omega_jja,1)
    for j = 1:size(omega_jja,2)
  
        omega_jja_series = squeeze(omega_jja(i,j,:));

        if all(isnan(omega_jja_series))   
            corr_omega_ea(i,j) = NaN;
            p_omega_ea(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(omega_jja_series, eani',sst_jja_nino34, 'Rows','complete');
        corr_omega_ea(i,j) = R;
        p_omega_ea(i,j) = P;
        clear omega_jja_series
    end
end
corr_omega_ea_flip=flip(corr_omega_ea,2);
p_omega_ea_flip=flip(p_omega_ea,2);


corr_u_eq_ea = zeros(size(u_eq_jja,1), size(u_eq_jja,2)); 
p_u_eq_ea = zeros(size(u_eq_jja,1), size(u_eq_jja,2));    

for i = 1:size(u_eq_jja,1)
    for j = 1:size(u_eq_jja,2)

        u_eq_jja_series = squeeze(u_eq_jja(i,j,:));

        if all(isnan(u_eq_jja_series))   
            corr_u_eq_ea(i,j) = NaN;
            p_u_eq_ea(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(u_eq_jja_series, eani',sst_jja_nino34, 'Rows','complete');
        corr_u_eq_ea(i,j) = R;
        p_u_eq_ea(i,j) = P;
        clear u_eq_jja_series
    end
end
corr_u_eq_ea_flip=flip(corr_u_eq_ea,2);
p_u_eq_ea_flip=flip(p_u_eq_ea,2);


corr_psi_ea = zeros(size(psi,1), size(psi,2)); 
p_psi_ea = zeros(size(psi,1), size(psi,2));     

for i = 1:size(psi,1)
    for j = 1:size(psi,2)

        psi_series = squeeze(psi(i,j,:));

        if all(isnan(psi_series))   
            corr_psi_ea(i,j) = NaN;
            p_psi_ea(i,j) = NaN;
            continue
        end
        [R, P] = partialcorr(psi_series, eani',sst_jja_nino34, 'Rows','complete');
        corr_psi_ea(i,j) = R;
        p_psi_ea(i,j) = P;
        clear psi_series
    end
end

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%plot figure%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


[leve_psi,lon_psi]=meshgrid(lev_sorted/100,lon_pi);
levsig=leve_psi;
lonsig=lon_psi;
levsig(p_u_eq_ca_flip>0.1)=nan;
lonsig(p_u_eq_ca_flip>0.1)=nan;
levsig(isnan(p_u_eq_ca_flip))=nan;
lonsig(isnan(p_u_eq_ca_flip))=nan;


figure
set(gcf,'Position',[100 200 900 600]);
hold on
contourf(lon_psi, leve_psi, corr_u_eq_ca_flip, 30, 'LineColor','none');
scatter(lonsig(1:3:end,:), levsig(1:3:end,:), 20, [0.7,0.7,0.7], ...
    'filled', 'MarkerEdgeColor', [0.7,0.7,0.7]);
psi_pos = corr_psi_ca;
psi_neg = corr_psi_ca;

psi_pos(psi_pos<=0) = NaN;   
psi_neg(psi_neg>=0) = NaN;  

max_val = max(psi_pos(:));
min_val = min(psi_pos(:));
levels = linspace(min_val, max_val, 5); 
levels = round(levels * 10) / 10; 


[C_pos_ca, h_pos_ca] = contour(lon_psi, leve_psi, psi_pos, levels, ...
    'LineColor', 'r', 'LineWidth', 1.6, 'LineStyle', '-', 'ShowText', 'on');


max_val_neg = max(psi_neg(:));
min_val_neg = min(psi_neg(:));
levels_neg = linspace(min_val_neg, max_val_neg, 5);
levels_neg = round(levels_neg * 10) / 10;

[C_neg_ca, h_neg_ca] = contour(lon_psi, leve_psi, psi_neg, levels_neg, ...
    'LineColor', 'b', 'LineWidth', 1.6, 'LineStyle', '--', 'ShowText', 'on');


clabel(C_pos_ca, h_pos_ca, 'FontSize', 10, 'FontWeight', 'bold', ...
    'Color', 'r', 'BackgroundColor', 'w', 'EdgeColor', 'k');

clabel(C_neg_ca, h_neg_ca, 'FontSize', 10, 'FontWeight', 'bold', ...
    'Color', 'b', 'BackgroundColor', 'w', 'EdgeColor', 'k');
quiver(lon_psi(1:5:end,:), leve_psi(1:5:end,:), ...
    zeros(size(corr_omega_ca_flip(1:5:end,:))), corr_omega_ca_flip(1:5:end,:)*200, ...
    0,'Color',[0.2 0.2 0.2], 'LineWidth',1.1);
xlim([1 360]) 
ylim([100 1000]) 

 xticks(60:60:360)  
 xticklabels({'60°E','120°E','180°','120°W','60°W','0°'})  
cb=colorbar('southoutside','FontSize',17,'FontWeight', 'bold','linewidth',1.0);
colormap(flip(usingNCLcolor('MPL_PRGn')));  

bnd_lon_r=10; bnd_lat_r=200;                   
x_r = [bnd_lon_r-9  bnd_lon_r+30 bnd_lon_r+30 bnd_lon_r-9];  
y_r = [bnd_lat_r-100 bnd_lat_r-100 bnd_lat_r+15 bnd_lat_r+15];    
patch(x_r,y_r,'w','LineWidth',1.5); hold on    
text(bnd_lon_r-4,bnd_lat_r-55,'(a)','FontSize', 20, 'fontname' ...
    , 'Arial Rounded MT Bold', 'FontWeight', 'bold'); hold on 


bnd_lon_r=312; bnd_lat_r=200;                  
x_r = [bnd_lon_r  bnd_lon_r+47 bnd_lon_r+47 bnd_lon_r];  
y_r = [bnd_lat_r-100 bnd_lat_r-100 bnd_lat_r bnd_lat_r];   
patch(x_r,y_r,'w','LineWidth',1.5); hold on     
z=0.1;
text(bnd_lon_r+14.0,bnd_lat_r-65,'0.1','FontSize',18,'fontname','Arial Rounded MT Bold'); hold on  
quiver(bnd_lon_r+14,bnd_lat_r-28,z.*200,0,0, ...
    'color','k','MaxHeadSize',20,'linewidth',1.5);         
ylabel('hPa');
caxis([-0.5 0.5])  
set(cb, 'Ticks', -0.5:0.1:0.5); 
set(cb, 'TickLabels', -0.5:0.1:0.5);
set(gca,'FontSize',24,'FontName','Arial','FontWeight','bold','LineWidth',1.0)
title('CANI–Circulation Partial Corr.(Nino3.4)','FontSize',20,'FontName','Arial','FontWeight','bold');
set(gca, 'YDir', 'reverse');



[leve_psi,lon_psi]=meshgrid(lev_sorted/100,lon_pi);
levsig=leve_psi;
lonsig=lon_psi;
levsig(p_u_eq_ea_flip>0.1)=nan;
lonsig(p_u_eq_ea_flip>0.1)=nan;
levsig(isnan(p_u_eq_ea_flip))=nan;
lonsig(isnan(p_u_eq_ea_flip))=nan;

figure
set(gcf,'Position',[100 200 900 600]);
hold on
contourf(lon_psi, leve_psi, corr_u_eq_ea_flip, 30, 'LineColor','none'); 
scatter(lonsig(1:3:end,:), levsig(1:3:end,:), 20, [0.7,0.7,0.7], ...
    'filled', 'MarkerEdgeColor', [0.7,0.7,0.7]);
psi_pos = corr_psi_ea;
psi_neg = corr_psi_ea;

psi_pos(psi_pos<=0) = NaN;  
psi_neg(psi_neg>=0) = NaN;   


max_val = max(psi_pos(:));
min_val = min(psi_pos(:));
levels = linspace(min_val, max_val, 5); 
levels = round(levels * 10) / 10; 


[C_pos_ea, h_pos_ea] = contour(lon_psi, leve_psi, psi_pos, levels, ...
    'LineColor', 'r', 'LineWidth', 1.6, 'LineStyle', '-', 'ShowText', 'on');


max_val_neg = max(psi_neg(:));
min_val_neg = min(psi_neg(:));
levels_neg = linspace(min_val_neg, max_val_neg, 5);
levels_neg = round(levels_neg * 10) / 10;

[C_neg_ea, h_neg_ea] = contour(lon_psi, leve_psi, psi_neg, levels_neg, ...
    'LineColor', 'b', 'LineWidth', 1.6, 'LineStyle', '--', 'ShowText', 'on');

clabel(C_pos_ea, h_pos_ea, 'FontSize', 10, 'FontWeight', 'bold', ...
    'Color', 'r', 'BackgroundColor', 'w', 'EdgeColor', 'k');

clabel(C_neg_ea, h_neg_ea, 'FontSize', 10, 'FontWeight', 'bold', ...
    'Color', 'b', 'BackgroundColor', 'w', 'EdgeColor', 'k');

quiver(lon_psi(1:5:end,:), leve_psi(1:5:end,:), ...
    zeros(size(corr_omega_ea_flip(1:5:end,:))), corr_omega_ea_flip(1:5:end,:)*200, ...
    0,'Color',[0.2 0.2 0.2], 'LineWidth',1.1);
xlim([1 360]) 
ylim([100 1000]) 

 xticks(60:60:360)  
 xticklabels({'60°E','120°E','180°','120°W','60°W','0°'})  
cb=colorbar('southoutside','FontSize',17,'FontWeight', 'bold','linewidth',1.0);
colormap(flip(usingNCLcolor('MPL_PRGn'))); 
bnd_lon_r=10; bnd_lat_r=200;                  
x_r = [bnd_lon_r-9  bnd_lon_r+30 bnd_lon_r+30 bnd_lon_r-9];  
y_r = [bnd_lat_r-100 bnd_lat_r-100 bnd_lat_r+15 bnd_lat_r+15];    
patch(x_r,y_r,'w','LineWidth',1.5); hold on     
text(bnd_lon_r-4,bnd_lat_r-55,'(b)','FontSize', 20, 'fontname' ...
    , 'Arial Rounded MT Bold', 'FontWeight', 'bold'); hold on 


bnd_lon_r=312; bnd_lat_r=200;                   
x_r = [bnd_lon_r  bnd_lon_r+47 bnd_lon_r+47 bnd_lon_r]; 
y_r = [bnd_lat_r-100 bnd_lat_r-100 bnd_lat_r bnd_lat_r];    
patch(x_r,y_r,'w','LineWidth',1.5); hold on     
z=0.1;
text(bnd_lon_r+14.0,bnd_lat_r-65,'0.1','FontSize',18,'fontname','Arial Rounded MT Bold'); hold on  % 需要人工稍微调整一下位置！！！
quiver(bnd_lon_r+14,bnd_lat_r-28,z.*200,0,0, ...
    'color','k','MaxHeadSize',20,'linewidth',1.5);         
ylabel('hPa');
caxis([-0.5 0.5])   
set(cb, 'Ticks', -0.5:0.1:0.5); 
set(cb, 'TickLabels', -0.5:0.1:0.5);
set(gca,'FontSize',24,'FontName','Arial','FontWeight','bold','LineWidth',1.0)
title('EANI–Circulation Partial Corr.(Nino3.4) ','FontSize',20,'FontName','Arial','FontWeight','bold');
set(gca, 'YDir', 'reverse');



