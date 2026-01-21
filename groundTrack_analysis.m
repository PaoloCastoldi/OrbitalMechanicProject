function groundTrack_analysis(y0 , t , n_orb,  PerturbedMotion , name,AM)

% DESCRIPTION:
% This functions allows you to plot different types of ground track and
% orbit rapresentations depending from the desired conditions;
%
% INPUT:
%   y0:  Initial state vector [km-km/s]
%   t : Time parameter of the last plotted orbit [s]
%   n_orb : Number of orbit of the spacecraft in the desired time interval;
%   Modified_a:      [1] if modified a for repeating ground track is considered
%                    [0] if perturbations are not considered
%   PerturbedMotion: [1] if perturbations are considered
%                    [0] if perturbations are not considered
%   name : Name of the desired condition of the ground track
%   AM: effective satellite projected area to total satellite mass ratio
%   [m^2/kg]
%   
% OUTPUT:
%        Plot of the desired ground track
% AUTHOR:
%   Paolo Castoldi, December 2023
% -------------------------------------------------------------------------

mu   = astroConstants(13); % Gravitational planetary constant 
greenwich0 = deg2rad(15);

% Divide state vector into position and velocity
r0 = y0(1:3);
v0 = y0(4:6);

% Case without perturbations
if PerturbedMotion == 0

    % Determine longitude and latitude from position and velocity
[~, ~, lon, lat] = groundTrack(r0,v0, greenwich0, n_orb, mu, 0,AM);

h = figure('Name',name,'NumberTitle','off');
set(h, 'Units', 'Normalized', 'OuterPosition', [.15 .25 .7 .7])
hold on;
axis equal;
set(gca,'XTick', -180:15:180,'XTickMode','manual');
set(gca,'YTick', -90:10:90,'YTickMode','manual');
xlim([-180,180]); ylim([-90,90]);
image_file = 'earth.jpg';
cdata = flip(imread(image_file));
imagesc([-180,180],[-90, 90],cdata);
for z = 1:length(lon)-1
     if abs(lon(z+1) - lon(z)) > 180        
         plot(lon(z), lat(z), '-r', 'LineWidth', 2);
         plot(lon(z+1), lat(z+1), '-r', 'LineWidth', 2);
     else
         plot([lon(z), lon(z+1)], [lat(z), lat(z+1)],'-r', 'LineWidth', 2);
     end
end
s=plot(lon(1), lat(1), 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b');
e=plot(lon(end), lat(end), 's', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'g');
legend([s,e], {'Staring Point','Ending Point'});
xlabel('Longitude \lambda   [deg]')
ylabel('Latitude \phi   [deg]')
title(name);


% Case with perturbations
elseif PerturbedMotion == 1

        % Determine longitude and latitude from position and velocity
[~, ~, lon, lat] = groundTrack(r0,v0, greenwich0, n_orb, mu, 1,AM);

h = figure('Name', name ,'NumberTitle','off');
set(h, 'Units', 'Normalized', 'OuterPosition', [.15 .25 .7 .7])
hold on;
axis equal;
set(gca,'XTick', -180:15:180,'XTickMode','manual');
set(gca,'YTick', -90:10:90,'YTickMode','manual');
xlim([-180,180]); ylim([-90,90]);
image_file = 'earth.jpg';
cdata      = flip(imread(image_file));
imagesc([-180,180],[-90, 90],cdata);
for z = 1:length(lon)-1
     if abs(lon(z+1) - lon(z)) > 180        
         plot(lon(z), lat(z), '-r', 'LineWidth', 2);
         plot(lon(z+1), lat(z+1), '-r', 'LineWidth', 2);
     else
         plot([lon(z), lon(z+1)], [lat(z), lat(z+1)], '-r', 'LineWidth', 2);
     end
end
s=plot(lon(1), lat(1), 'o', 'MarkerSize', 10, 'MarkerFaceColor', 'b', 'MarkerEdgeColor', 'b');
e=plot(lon(end), lat(end), 's', 'MarkerSize', 10, 'MarkerFaceColor', 'y', 'MarkerEdgeColor', 'g');
legend([s,e], {'Staring Point','Ending Point'});
xlabel('Longitude \lambda   [deg]')
ylabel('Latitude \phi   [deg]')
title(name);

end