clear; close all; clc
fileu   = 'J:\atlninowptc\uwnd.mon.mean.nc';
filev   = 'J:\atlninowptc\vwnd.mon.mean.nc';
filehgt = 'J:\atlninowptc\hgt.mon.mean.nc';
var_hgt = ncread(filehgt,'hgt');     % lon x lat x lev x time
var_u   = ncread(fileu,'uwnd');
var_v   = ncread(filev,'vwnd');
var_lev = ncread(filev,'level');

lon_pi = ncread(fileu,'lon');        % 0–360
lat_pi = ncread(fileu,'lat');

load('J:\atlninowptc\twokindsnino\caeaindex.mat');

%% ========= 0–360 → -180–180 =========
lon_raw = lon_pi;
lon_new = lon_raw;
lon_new(lon_raw >= 180) = lon_raw(lon_raw >= 180) - 360;

[lon_sorted, idx_lon] = sort(lon_new);
lon0 = -80;
[~, i0] = min(abs(lon_sorted - lon0));

lon_rot = [lon_sorted(i0:end); lon_sorted(1:i0-1) + 360];
idx_rot = [idx_lon(i0:end); idx_lon(1:i0-1)];

[lon, lat] = meshgrid(lon_rot, lat_pi);

cani_2D = reshape(cani_1980,[12,45]);
eani_2D = reshape(eani_1980,[12,45]);

cani = mean(cani_2D(6:8,:),1);
eani = mean(eani_2D(6:8,:),1);
load('J:\atlninowptc\twokindsnino\ninoindex.mat');

klev = 10;   % 200 hPa

uw_re  = reshape(squeeze(var_u(idx_rot,:,klev,385:924)), [144 73 12 45]);
vw_re  = reshape(squeeze(var_v(idx_rot,:,klev,385:924)), [144 73 12 45]);
hgt_re = reshape(squeeze(var_hgt(idx_rot,:,klev,385:924)),[144 73 12 45]);
uw_nino  = squeeze(nanmean(uw_re(:,:,6:8,:),3));
vw_nino  = squeeze(nanmean(vw_re(:,:,6:8,:),3));
hgt_nino = squeeze(nanmean(hgt_re(:,:,6:8,:),3));
Ru=zeros(144,73);
Rv=zeros(144,73);
Rhgt=zeros(144,73);
for i=1:144
    for j=1:73
        [R_u, P_u] =corr(squeeze(uw_nino(i,j,:)),sst_jja_nino34);
        [R_v, P_v] =corr(squeeze(vw_nino(i,j,:)),sst_jja_nino34);
        [R_hgt, P_hgt] =corr(squeeze(hgt_nino(i,j,:)),sst_jja_nino34);
        Ru(i,j)=R_u;
        Rv(i,j)=R_v;
        Rhgt(i,j)=R_hgt;
    end
end

for yy=1:size(uw_nino,3)
    uw_jja(:,:,yy) = uw_nino(:,:,yy)-uw_nino(:,:,yy).*Ru;
    vw_jja(:,:,yy) = vw_nino(:,:,yy)-vw_nino(:,:,yy).*Rv;
    hgt_jja(:,:,yy) = hgt_nino(:,:,yy)-hgt_nino(:,:,yy).*Rhgt;
end

uw = nanmean(uw_jja,3);
vw = nanmean(vw_jja,3);
hgt = hgt_jja(:,:,1:45);

nlon = size(hgt,1);
nlat = size(hgt,2);
time_len = size(hgt,3);

b_CA = nan(nlon,nlat);
b_EA = nan(nlon,nlat);
p_CA = nan(nlon,nlat);
p_EA = nan(nlon,nlat);

for i = 1:nlon
    for j = 1:nlat
        y = squeeze(hgt(i,j,:));

        [b,~,~,~,stats] = regress(y,[cani' ones(time_len,1)]);
        b_CA(i,j) = b(1);
        p_CA(i,j) = stats(3);

        [b,~,~,~,stats] = regress(y,[eani' ones(time_len,1)]);
        b_EA(i,j) = b(1);
        p_EA(i,j) = stats(3);
    end
end

%% ================= WAF =================
lev = 200;
[psia_CA,Wx_CA,Wy_CA] = WAF(lon_rot,lat_pi,lev,b_CA*9.8,uw,vw);
[psia_EA,Wx_EA,Wy_EA] = WAF(lon_rot,lat_pi,lev,b_EA*9.8,uw,vw);
Wx_CA(:,29:45)=nan;
Wy_CA(:,29:45)=nan;
Wx_EA(:,29:45)=nan;
Wy_EA(:,29:45)=nan;

lon_sig = lon'; lat_sig = lat';

lonca_sig = lon_sig; latca_sig = lat_sig;
lonca_sig(p_CA>0.1) = nan;
latca_sig(p_CA>0.1) = nan;

lonea_sig = lon_sig; latea_sig = lat_sig;
lonea_sig(p_EA>0.1) = nan;
latea_sig(p_EA>0.1) = nan;

%% ================= CA =================
figure;
set(gcf,'Position',[100 200 900 600]);
m_proj('miller','lon',[-80 280],'lat',[5 80]);
m_contourf(lon,lat,b_CA',20,'LineColor','none'); hold on
m_scatter(lonca_sig,latca_sig,8,[0.4660 0.6740 0.1880],'filled');
m_quiver(lon(1:2:end,1:2:end),lat(1:2:end,1:2:end),Wx_CA(1:2:end,1:2:end)'*100,Wy_CA(1:2:end,1:2:end)'*100,0,'k','linewidth',1.5);
title('CANI regression (WAF & GPH 200-hPa)','FontSize',20,'FontWeight','bold')
colormap(usingNCLcolor('MPL_coolwarm')); 
cb=colorbar('eastoutside','FontSize',15,'FontWeight', 'bold','linewidth',1.0);
set(cb, 'Ticks', -16:8:16); 
set(cb, 'TickLabels', -16:8:16);
caxis([-16 16]);
m_coast('linewidth',2,'color',[0.4 0.4 0.4]);

bnd_lon_r = -65; bnd_lat_r = 75;
x_r = [bnd_lon_r-13 bnd_lon_r+13 bnd_lon_r+13 bnd_lon_r-13];
y_r = [bnd_lat_r-5 bnd_lat_r-5 bnd_lat_r+5 bnd_lat_r+5];
m_patch(x_r, y_r, 'w', 'LineWidth', 1.5);
m_text(bnd_lon_r-10, bnd_lat_r+1.0, '(c)', 'FontSize', 20, 'fontname' ...
    , 'Arial Rounded MT Bold', 'FontWeight', 'bold');
bnd_lon_r = 262; bnd_lat_r = 75;
x_r = [bnd_lon_r-15 bnd_lon_r+15 bnd_lon_r+15 bnd_lon_r-15];
y_r = [bnd_lat_r-5 bnd_lat_r-5 bnd_lat_r+5 bnd_lat_r+5];
m_patch(x_r,y_r,'w','LineWidth',1.5); hold on     
z=0.05;
m_text(bnd_lon_r-12,bnd_lat_r+1.5,'0.05','FontSize',15,'fontname','Arial Rounded MT Bold'); hold on  
m_quiver(bnd_lon_r-8,bnd_lat_r-2,z.*100,0,0, ...
    'color','k','MaxHeadSize',20,'linewidth',1.5);        

m_grid('tickdir', 'out', 'linewidth', 2, 'fontsize', 24, ...
       'xtick', -60:60:280, ...  
       'ytick', 0:20:80);        
%% ================= EA =================
figure;
set(gcf,'Position',[100 200 900 600]);
m_proj('miller','lon',[-80 280],'lat',[5 80]);
m_contourf(lon,lat,b_EA',20,'LineColor','none'); hold on
m_scatter(lonea_sig,latea_sig,8,[0.4660 0.6740 0.1880],'filled');
m_quiver(lon(1:2:end,1:2:end),lat(1:2:end,1:2:end),Wx_EA(1:2:end,1:2:end)'*100,Wy_EA(1:2:end,1:2:end)'*100,0,'k','linewidth',1.5);
title('EANI regression (WAF & GPH 200-hPa)','FontSize',20,'FontWeight','bold')
colormap(usingNCLcolor('MPL_coolwarm'));
cb=colorbar('eastoutside','FontSize',15,'FontWeight', 'bold','linewidth',1.0);
set(cb, 'Ticks', -16:8:16); 
set(cb, 'TickLabels', -16:8:16);
caxis([-16 16]);
m_coast('linewidth',2,'color',[0.4 0.4 0.4]);


bnd_lon_r = -65; bnd_lat_r = 75;
x_r = [bnd_lon_r-13 bnd_lon_r+13 bnd_lon_r+13 bnd_lon_r-13];
y_r = [bnd_lat_r-5 bnd_lat_r-5 bnd_lat_r+5 bnd_lat_r+5];
m_patch(x_r, y_r, 'w', 'LineWidth', 1.5);
m_text(bnd_lon_r-10, bnd_lat_r+1.0, '(d)', 'FontSize', 20, 'fontname' ...
    , 'Arial Rounded MT Bold', 'FontWeight', 'bold');

bnd_lon_r = 262; bnd_lat_r = 75;
x_r = [bnd_lon_r-15 bnd_lon_r+15 bnd_lon_r+15 bnd_lon_r-15];
y_r = [bnd_lat_r-5 bnd_lat_r-5 bnd_lat_r+5 bnd_lat_r+5];
m_patch(x_r,y_r,'w','LineWidth',1.5); hold on     
z=0.05;
m_text(bnd_lon_r-12,bnd_lat_r+1.5,'0.05','FontSize',15,'fontname','Arial Rounded MT Bold'); hold on 
m_quiver(bnd_lon_r-8,bnd_lat_r-2,z.*100,0,0, ...
    'color','k','MaxHeadSize',20,'linewidth',1.5);         

m_grid('tickdir', 'out', 'linewidth', 2, 'fontsize', 24, ...
       'xtick', -60:60:280, ... 
       'ytick', 0:20:80);        
