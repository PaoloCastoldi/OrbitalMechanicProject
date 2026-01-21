function plot_sphere(x, y, z, radius, label, imagepath)

% plot_sphere.m - Plot a sphere at specified coordinates with a given radius
%
% PROTOTYPE:
%   plot_sphere(x, y, z, radius, label, imagepath)
%
% DESCRIPTION:
% This functions allows you to draw a shopere in a three dimensions graph,
% given the coordinates and the radius.
%
% INPUT:
%   x, y, z :  Coordinates of the position of the sphere [km]
%   radius :   radius of the sphere that we want to graph [km]
%   label :    label of the graph
%   imagepath: if present, it is also possible to upload an image as the
%              textiure of the sphere
%              0 : no image to upload
%
% OUTPUT:
%   sphere in a 3D space
%
% AUTHOR:
%   Silvia Di Chiara, September 2023
% -------------------------------------------------------------------------

   
[X, Y, Z] = sphere(20); 
    X = radius * X + x;
    Y = radius * Y + y;
    Z = radius * Z + z;

    % Load image  
    if imagepath == 0
        surf(X, Y, Z);
    else
        img = imread(imagepath); 
        flippedimg = flip(img);
        surf(X, Y, Z, 'CData', flippedimg, 'FaceColor', 'texturemap', 'EdgeColor', 'none');
    end

    % Add a label
    text(x, y, z, label, 'FontSize', 8, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
    
    % Set equal scaling along all axes
    axis equal;
end
