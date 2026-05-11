% readCERESdata.m
%
% Rosie Howard
% 16 March 2026

%% load data
clear;
fpath = '/Users/rosie/Documents/Micromet/Wetland_SurfaceCooling/RadiativeKernels_Albedo/data';
addpath(genpath(fpath));


% global files with TOA and SFC info( 1x1° res, monthly)
% First used cdo utility in terminal to merge two netcdf files into one:
% 'cdo mergetime CERES_EBAF_Ed4.2.1_Subset_200003-201412.nc CERES_EBAF_Ed4.2.1_Subset_201501-202512.nc CERES_EBAF_Ed4.2.1_200003-202509.nc'

filename = 'CERES_EBAF_Ed4.2.1_200003-202512.nc';           % CERES EBAF global data Mar 2000 - Sept 2025   

%==============================================================================================
% *** DO NOT USE ***
% *** This data has errors (see email from larc-ceres-help@mail.nasa.gov dated 7 April 2026 ***
% filename = 'CERES_EBAF_Ed4.2.1_200003-202509_OLD.nc';           % CERES EBAF global data Mar 2000 - Sept 2025   
% filename1 = 'CERES_EBAF_Ed4.2.1_Subset_200003-201412.nc';    % CERES EBAF global data Mar 2000 - Dec 2014
% filename2 = 'CERES_EBAF_Ed4.2.1_Subset_201501-202509.nc';    % CERES EBAF global data Jan 2015 - Sept 2025
%==============================================================================================


% pick file
% filename = filename1;

% OLD files (only TOA)
% filename = 'CERES_EBAF-TOA_Ed4.2.1_Subset_200003-202512.nc';    % CERES EBAF global data (downloaded 16 March 2026)
% filename = 'CERES_EBAF-TOA_Ed4.2.1_Subset_200003-202512_REGIONAL.nc';    % CERES EBAF data (downloaded 6 March 2026)



%% define data

res = 1;    % CERES EBAF data has resolution of 1°x1° (kept this in in case we find other data with different resolution)

lat = ncread(fullfile(fpath,filename),'lat');   % 1° res
lon = ncread(fullfile(fpath,filename),'lon');  % 1° res

lon1=rem((lon+180),360)-180;
lat_grid = repmat(rot90(lat(1):res:lat(end)),[1 length(lon)]);    % dimensions of ERA5 data from Chris
lon_grid = repmat(lon(1):res:lon(end),[length(lat) 1]);
lon_grid1 = rem((lon_grid+180),360)-180;

time_data_raw = ncread(fullfile(fpath,filename),'time');    % time in hours (days since 2000-03-01 00:00:00)

info = ncinfo(filename, 'time');
time_units = info.Attributes(find(strcmp({info.Attributes.Name}, 'units'))).Value;

% Example units: 'hours since 1900-01-01 00:00:0.0'
% Find the start of the date string after 'since'
startIndex = strfind(time_units, 'since') + length('since');
refDateStr = strtrim(time_units(startIndex:end));

% Use the 'Format' and 'TimeZone' might be needed based on your file's attributes
% The 'time_units' string often contains all necessary information for datetime

% Example for "hours since 1900-01-01 00:00:0.0"
% matlab_time = datetime(time_data_raw, 'units', 'days', 'ReferenceDate', refDateStr);

% a = cast(time_h,'double');
% times_h = double(a/24 + datenum('1900-01-01 00:00:00'));
% times_h = datestr(times_h,'dd-mm-yyyy HH:MM:SS');

SW_incoming_TOA = ncread(fullfile(fpath,filename),'solar_mon');
SW_outgoing_TOA = ncread(fullfile(fpath,filename),'toa_sw_all_mon');
SW_incoming_SFC = ncread(fullfile(fpath,filename),'sfc_sw_down_all_mon');
SW_outgoing_SFC = ncread(fullfile(fpath,filename),'sfc_sw_up_all_mon');

% T = SW_incoming_SFC/SW_incoming_TOA;
% a_s = SW_outgoing_SFC/SW_incoming_SFC;

% data: days since 15th March 2000 (for both global files)
% if strcmp(filename,filename1)
%     months = {'mid-March','mid-April','mid-May',...
%                 'mid-June','mid-July','mid-August',...
%                 'mid-Sept','mid-Oct','mid-Nov',...
%                 'mid-Dec','mid-Jan','mid-Feb'}; %#ok<UNRCH>
% elseif strcmp(filename,filename2)
%     months = {'mid-Jan','mid-Feb','mid-March',...
%                 'mid-April','mid-May','mid-June',...
%                 'mid-July','mid-August','mid-Sept',...
%                 'mid-Oct','mid-Nov','mid-Dec'};
% end

% test plot
months = {'mid-March','mid-April','mid-May',...
                'mid-June','mid-July','mid-August',...
                'mid-Sept','mid-Oct','mid-Nov',...
                'mid-Dec','mid-Jan','mid-Feb'}; 
count = 1;
for i = 1:length(months)
    h = pcolor(lon,lat,squeeze(SW_incoming_TOA(:,:,count))');
    set(h,'edgeColor','none');
    % contourf(lon,lat, squeeze(SW_incoming_TOA(:,:,i))','EdgeColor','none'); 
    colorbar
    title(months{i});
    count = count + 1;
end
%% define locations and find nearest neighbour data 

% Young, Hogg, and ORG are not unique because of 1°x1° resolution

% Manitoba sites
location_Young = [50.3623, -100.2024];  % EM1
location_Hogg  = [50.3705, -100.5339];  % EM2
location_OHM   = [50.1737, -97.1231];   % EM3
location_ORG   = [50.0241, -100.5720];  % organic cropland
location_CON   = [49.3382, -98.3676];   % conventional cropland

% Young
nn_lat_Young = round_to_nearest_half_no_whole(location_Young(1));
nn_lon_Young = round_to_nearest_half_no_whole(location_Young(2));
[a_lat_Young,b_lon_Young] = find(lat_grid == nn_lat_Young & lon_grid1 == nn_lon_Young); % a is lat coord, b is long coord

% nn_lat_Young = (round(location_Young(1)*(1/res)))/(1/res);    % nearest neighbour to 1 deg [CERES EBAF resolution)]
% nn_lon_Young = (round(location_Young(2)*(1/res)))/(1/res);

% Hogg
nn_lat_Hogg = round_to_nearest_half_no_whole(location_Hogg(1));
nn_lon_Hogg = round_to_nearest_half_no_whole(location_Hogg(2));
[a_lat_Hogg,b_lon_Hogg] = find(lat_grid == nn_lat_Hogg & lon_grid1 == nn_lon_Hogg);     

% OHM
nn_lat_OHM = round_to_nearest_half_no_whole(location_OHM(1));
nn_lon_OHM = round_to_nearest_half_no_whole(location_OHM(2));
[a_lat_OHM,b_lon_OHM] = find(lat_grid == nn_lat_OHM & lon_grid1 == nn_lon_OHM);

% ORG
nn_lat_ORG = round_to_nearest_half_no_whole(location_ORG(1));
nn_lon_ORG = round_to_nearest_half_no_whole(location_ORG(2));
[a_lat_ORG,b_lon_ORG] = find(lat_grid == nn_lat_ORG & lon_grid1 == nn_lon_ORG);

% CON
nn_lat_CON = round_to_nearest_half_no_whole(location_CON(1));
nn_lon_CON = round_to_nearest_half_no_whole(location_CON(2));
[a_lat_CON,b_lon_CON] = find(lat_grid == nn_lat_CON & lon_grid1 == nn_lon_CON);

% collect lat/lon together
nn_Young = [nn_lon_Young,nn_lat_Young];
nn_Hogg = [nn_lon_Hogg,nn_lat_Hogg];
nn_OHM = [nn_lon_OHM,nn_lat_OHM];
nn_ORG = [nn_lon_ORG,nn_lat_ORG];
nn_CON = [nn_lon_CON,nn_lat_CON];

% all
nn = cat(1,nn_Young,nn_Hogg,nn_OHM,nn_ORG,nn_CON);

% function to round 0.5 (always, no whole numbers, these are the grid box coords)
function rounded_val = round_to_nearest_half_no_whole(x)
    % Round to the nearest 0.5
    rounded_intermediate = round(x * 2) / 2; 
    eps = 1e-10;
    % Check if the result is a whole number (i.e., has a fractional part of 0)
    % Use a small tolerance for floating point comparisons
    if abs(mod(rounded_intermediate, 1)) < eps || abs(mod(rounded_intermediate, 1)) > 1 - eps
        % If it is a whole number, force it to the next higher 0.5 value
        % This logic forces it to a non-whole number
        rounded_val = floor(x) + 0.5;
        % Handle edge cases where x is already exactly 0.5 more than a whole number
        if abs(rounded_val - x) > abs((floor(x) + 1.5) - x)
            rounded_val = floor(x) + 1.5;
        end
    else
        % Otherwise, the 0.5 rounding is already a non-whole number, so keep it
        rounded_val = rounded_intermediate;
    end
end

%% calculate radiative kernel, K_ISO

[a,b,c] = size(SW_incoming_TOA);    % lon, lat, time

% TOA incoming SW (down)
for t = 1:c 
    SW_dn_TOA = squeeze(SW_incoming_TOA(:,:,t));
    SW_dn_TOA = rot90(SW_dn_TOA,1);

    SW_dn_TOA_Young(t) = SW_dn_TOA(a_lat_Young,b_lon_Young);
    SW_dn_TOA_Hogg(t) = SW_dn_TOA(a_lat_Hogg,b_lon_Hogg);
    SW_dn_TOA_OHM(t) = SW_dn_TOA(a_lat_OHM,b_lon_OHM);
    SW_dn_TOA_ORG(t) = SW_dn_TOA(a_lat_ORG,b_lon_ORG);
    SW_dn_TOA_CON(t) = SW_dn_TOA(a_lat_CON,b_lon_CON);
end
SW_dn_TOA_ALL = cat(1,SW_dn_TOA_Young,SW_dn_TOA_Hogg,SW_dn_TOA_OHM,SW_dn_TOA_ORG,SW_dn_TOA_CON);

% TOA outgoing SW (up)
for t = 1:c 
    SW_up_TOA = squeeze(SW_outgoing_TOA(:,:,t));
    SW_up_TOA = rot90(SW_up_TOA,1);

    SW_up_TOA_Young(t) = SW_up_TOA(a_lat_Young,b_lon_Young);
    SW_up_TOA_Hogg(t) = SW_up_TOA(a_lat_Hogg,b_lon_Hogg);
    SW_up_TOA_OHM(t) = SW_up_TOA(a_lat_OHM,b_lon_OHM);
    SW_up_TOA_ORG(t) = SW_up_TOA(a_lat_ORG,b_lon_ORG);
    SW_up_TOA_CON(t) = SW_up_TOA(a_lat_CON,b_lon_CON);
end
SW_up_TOA_ALL = cat(1,SW_up_TOA_Young,SW_up_TOA_Hogg,SW_up_TOA_OHM,SW_up_TOA_ORG,SW_up_TOA_CON);

% Surface incoming SW (down)
for t = 1:c 
    SW_dn_SFC = squeeze(SW_incoming_SFC(:,:,t));
    SW_dn_SFC = rot90(SW_dn_SFC,1);

    SW_dn_SFC_Young(t) = SW_dn_SFC(a_lat_Young,b_lon_Young);
    SW_dn_SFC_Hogg(t) = SW_dn_SFC(a_lat_Hogg,b_lon_Hogg);
    SW_dn_SFC_OHM(t) = SW_dn_SFC(a_lat_OHM,b_lon_OHM);
    SW_dn_SFC_ORG(t) = SW_dn_SFC(a_lat_ORG,b_lon_ORG);
    SW_dn_SFC_CON(t) = SW_dn_SFC(a_lat_CON,b_lon_CON);
end
SW_dn_SFC_ALL = cat(1,SW_dn_SFC_Young,SW_dn_SFC_Hogg,SW_dn_SFC_OHM,SW_dn_SFC_ORG,SW_dn_SFC_CON);

% Surface outgoing SW (up)
for t = 1:c 
    SW_up_SFC = squeeze(SW_outgoing_SFC(:,:,t));
    SW_up_SFC = rot90(SW_up_SFC,1);

    SW_up_SFC_Young(t) = SW_up_SFC(a_lat_Young,b_lon_Young);
    SW_up_SFC_Hogg(t) = SW_up_SFC(a_lat_Hogg,b_lon_Hogg);
    SW_up_SFC_OHM(t) = SW_up_SFC(a_lat_OHM,b_lon_OHM);
    SW_up_SFC_ORG(t) = SW_up_SFC(a_lat_ORG,b_lon_ORG);
    SW_up_SFC_CON(t) = SW_up_SFC(a_lat_CON,b_lon_CON);
end
SW_up_SFC_ALL = cat(1,SW_up_SFC_Young,SW_up_SFC_Hogg,SW_up_SFC_OHM,SW_up_SFC_ORG,SW_up_SFC_CON);

% Clearness index
T_Young = SW_dn_SFC_Young./SW_dn_TOA_Young;
T_Hogg = SW_dn_SFC_Hogg./SW_dn_TOA_Hogg;
T_OHM = SW_dn_SFC_OHM./SW_dn_TOA_OHM;
T_ORG = SW_dn_SFC_ORG./SW_dn_TOA_ORG;
T_CON = SW_dn_SFC_CON./SW_dn_TOA_CON;

T_ALL = cat(1,T_Young,T_Hogg,T_OHM,T_ORG,T_CON);

% Surface albedo
alb_Young = SW_up_SFC_Young./SW_dn_SFC_Young;
alb_Hogg = SW_up_SFC_Hogg./SW_dn_SFC_Hogg;
alb_OHM = SW_up_SFC_OHM./SW_dn_SFC_OHM;
alb_ORG = SW_up_SFC_ORG./SW_dn_SFC_ORG;
alb_CON = SW_up_SFC_CON./SW_dn_SFC_CON;
alb_ALL = cat(1,alb_Young,alb_Hogg,alb_OHM,alb_ORG,alb_CON);

% single-pass reflectance coefficient
r_Young = (SW_dn_TOA_Young.*SW_up_TOA_Young - SW_dn_SFC_Young.*SW_up_SFC_Young)./(SW_dn_TOA_Young.^2 - SW_up_SFC_Young.^2);
r_Hogg = (SW_dn_TOA_Hogg.*SW_up_TOA_Hogg - SW_dn_SFC_Hogg.*SW_up_SFC_Hogg)./(SW_dn_TOA_Hogg.^2 - SW_up_SFC_Hogg.^2);
r_OHM = (SW_dn_TOA_OHM.*SW_up_TOA_OHM - SW_dn_SFC_OHM.*SW_up_SFC_OHM)./(SW_dn_TOA_OHM.^2 - SW_up_SFC_OHM.^2);
r_ORG = (SW_dn_TOA_ORG.*SW_up_TOA_ORG - SW_dn_SFC_ORG.*SW_up_SFC_ORG)./(SW_dn_TOA_ORG.^2 - SW_up_SFC_ORG.^2);
r_CON = (SW_dn_TOA_CON.*SW_up_TOA_CON - SW_dn_SFC_CON.*SW_up_SFC_CON)./(SW_dn_TOA_CON.^2 - SW_up_SFC_CON.^2);
r_ALL = cat(1,r_Young,r_Hogg,r_OHM,r_ORG,r_CON);

% single-pass absorption coefficient
a_Young = 1 - r_Young - T_Young.*(1 - alb_Young.*r_Young);
a_Hogg = 1 - r_Hogg - T_Hogg.*(1 - alb_Hogg.*r_Hogg);
a_OHM = 1 - r_OHM - T_OHM.*(1 - alb_OHM.*r_OHM);
a_ORG = 1 - r_ORG - T_ORG.*(1 - alb_ORG.*r_ORG);
a_CON = 1 - r_CON - T_CON.*(1 - alb_CON.*r_CON);

a_ALL = cat(1,a_Young,a_Hogg,a_OHM,a_ORG,a_CON);

% isotropic kernel, K_ISO_alb
K_ISO_alb_Young = (SW_dn_TOA_Young.*(1 - r_Young - a_Young).^2)./(1 - r_Young.*alb_Young).^2;
K_ISO_alb_Hogg = (SW_dn_TOA_Hogg.*(1 - r_Hogg - a_Hogg).^2)./(1 - r_Hogg.*alb_Hogg).^2;
K_ISO_alb_OHM = (SW_dn_TOA_OHM.*(1 - r_OHM - a_OHM).^2)./(1 - r_OHM.*alb_OHM).^2;
K_ISO_alb_ORG = (SW_dn_TOA_ORG.*(1 - r_ORG - a_ORG).^2)./(1 - r_ORG.*alb_ORG).^2;
K_ISO_alb_CON = (SW_dn_TOA_CON.*(1 - r_CON - a_CON).^2)./(1 - r_CON.*alb_CON).^2;
K_ISO_alb_ALL = cat(1,K_ISO_alb_Young,K_ISO_alb_Hogg,K_ISO_alb_OHM,K_ISO_alb_ORG,K_ISO_alb_CON);

%% to calculate/quantify the surface contribution to the TOA outgoing SW (in response to an albedo perturbation at the surface)
% – or the partial derivative of SW_up_TOA_sfc with respect to albedo (alb)

% input monthly albedo data:
sfc_alb = rand(size(K_ISO_alb_Young));
sfc_alb = (round(sfc_alb*100))/100;

SW_up_TOA_sfc_contribution_alb_ALL = K_ISO_alb_ALL.*sfc_alb;

%% write data to CSV file

outpath = '/Users/rosie/Documents/Micromet/Wetland_SurfaceCooling/RadiativeKernels_Albedo/output';
outfilename = 'radiative-kernel-MB-sites.csv';

% contruct datetime array:
startDate = datetime(2000, 3, 15);      % March 2000            
endDate = datetime(2025,12, 15);        % December 2025

allDates = startDate:calmonths(1):endDate;

% output array:
% isotropic kernel, TOA downwelling shortwave, TOA upwelling shortwave, 
% SFC downwelling shortwave, SFC upwelling shortwave, clearness index, 
% surface albedo, reflectance coefficient, absorption coefficient

headers = {'Date','K_ISO_alb_Young','K_ISO_alb_Hogg','K_ISO_alb_OHM','K_ISO_alb_ORG','K_ISO_alb_CON'...
           'SW_dn_TOA_Young','SW_dn_TOA_Hogg','SW_dn_TOA_OHM','SW_dn_TOA_ORG','SW_dn_TOA_CON'...
           'SW_up_TOA_Young','SW_up_TOA_Hogg','SW_up_TOA_OHM','SW_up_TOA_ORG','SW_up_TOA_CON'...
           'SW_dn_SFC_Young','SW_dn_SFC_Hogg','SW_dn_SFC_OHM','SW_dn_SFC_ORG','SW_dn_SFC_CON'...
           'SW_up_SFC_Young','SW_up_SFC_Hogg','SW_up_SFC_OHM','SW_up_SFC_ORG','SW_up_SFC_CON'...
           'T_Young','T_Hogg','T_OHM','T_ORG','T_CON'...
           'alb_Young','alb_Hogg','alb_OHM','alb_ORG','alb_CON'...
           'r_Young','r_Hogg','r_OHM','r_ORG','r_CON'...
           'a_Young','a_Hogg','a_OHM','a_ORG','a_CON'... 
           };

T = table(allDates',...
            K_ISO_alb_Young',K_ISO_alb_Hogg',K_ISO_alb_OHM',K_ISO_alb_ORG',K_ISO_alb_CON',...
            SW_dn_TOA_Young',SW_dn_TOA_Hogg',SW_dn_TOA_OHM',SW_dn_TOA_ORG',SW_dn_TOA_CON',...
            SW_up_TOA_Young',SW_up_TOA_Hogg',SW_up_TOA_OHM',SW_up_TOA_ORG',SW_up_TOA_CON',...
            SW_dn_SFC_Young',SW_dn_SFC_Hogg',SW_dn_SFC_OHM',SW_dn_SFC_ORG',SW_dn_SFC_CON',...
            SW_up_SFC_Young',SW_up_SFC_Hogg',SW_up_SFC_OHM',SW_up_SFC_ORG',SW_up_SFC_CON',...
            T_Young',T_Hogg',T_OHM',T_ORG',T_CON',...
            alb_Young',alb_Hogg',alb_OHM',alb_ORG',alb_CON',...
            r_Young',r_Hogg',r_OHM',r_ORG',r_CON',...
            a_Young',a_Hogg',a_OHM',a_ORG',a_CON',...
            'VariableNames', headers);

% write table to file
writetable(T, fullfile(outpath,outfilename));


%% plot output

figure(1)
set(gcf,'color','white');
clf
ax(1) = subplot(5,1,1:2);
plot(K_ISO_alb_ALL','x-');
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
% xlabel('Year')
ylabel('K_ISO_alb (W/m^2)','Interpreter','none')

legend('Young','Hogg','OHM','ORG','CON')
title('Monthly isotropic radiative kernel with respect to albedo (Mar 2000 - Dec 2025)')

ax(2) = subplot(5,1,3:4);
plot(SW_up_TOA_sfc_contribution_alb_ALL','x-')
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
% xlabel('Year')
ylabel('\Delta TOA outgoing SW (W/m^2)'); %,'Interpreter','none')
title('TOA outgoing SW response to changes in surface albedo (Mar 2000 - Dec 2025)')

ax(3) = subplot(5,1,5);
plot(sfc_alb,'o-')
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
xlabel('Year')
ylabel('Surface albedo')
title('Randomly generated surface albedo for input to eqn. (8)')

linkaxes(ax,'x')

%% other checks

figure(2)
set(gcf,'color','white');
clf
% ax(1) = subplot(5,1,1:2);
plot(alb_ALL','x-');
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
title('albedo')

figure(3)
set(gcf,'color','white');
clf
% ax(1) = subplot(5,1,1:2);
plot(r_ALL','x-');
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
title('reflectance coefficient')

figure(4)
set(gcf,'color','white');
clf
% ax(1) = subplot(5,1,1:2);
plot(a_ALL','x-');
grid on
xlim([-1 c])   % 178 months in file 1
set(gca,'XTick',-1:12:c+1)
set(gca,'XTickLabel',2000:2025)
title('absorption coefficient')

% plot site locations in relation to gridcells
% figure(5)
% plot(location_Young,'x')

% % Old code when data was in two files
% figure(1)
% clf
% plot(K_ISO_alb_ALL','x-');
% grid on
% xlim([-1 c])   % 178 months in file 1
% set(gca,'XTick',-1:12:c+1)
% set(gca,'XTickLabel',2000:2015)
% xlabel('Year')
% ylabel('K_ISO_alb','Interpreter','none')
% 
% legend('Young','Hogg','OHM','ORG','CON')
% title('Monthly isotropic radiative kernel with respect to albedo')
% 
% figure(2)
% clf
% plot(K_ISO_alb_ALL','x-');
% grid on
% xlim([1 c])   % 129 months in file 2
% set(gca,'XTick',1:12:c+1)
% set(gca,'XTickLabel',2015:2025)
% xlabel('Year')
% ylabel('K_ISO_alb','Interpreter','none')
% 
% legend('Young','Hogg','OHM','ORG','CON')
% title('Monthly isotropic radiative kernel with respect to albedo')
% % title('(Young, Hogg, and ORG sites are not unique due to 1x1 deg resolution)')