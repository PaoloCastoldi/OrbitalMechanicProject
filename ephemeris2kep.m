function [Set_Datas] = ephemeris2kep(NameFile,t_span,HeaderLines_start)
%           Organizing the keplerian elements from a selected ephemeris
%           Inputs: 
%[1x1]          NameFile : string of the ephemeris file
%[1x1]          t_span : Time span ;
%[1x1]          HeaderLines : Start of the file datas ;
%           Outputs:
%[Nx6]          Set_Datas = Data set of ephemeris :
%               - Set_Datas(N,1) =  a : semi-major axis [km]
%               - Set_Datas(N,2) =  e : norm of eccentricity
%               - Set_Datas(N,3) =  i : inclination angle [deg]
%               - Set_Datas(N,4) =  RAAN : Right Ascension of Ascending Node [deg]
%               - Set_Datas(N,5) =  ArgP : Argument of Pericentre [deg]
%               - Set_Datas(N,6) =  Theta : True Anomaly [deg]
%           Contributor:
%               Alessandro Castelanelli Oddo
%           Version:
%               30/12/23 : First Version
Set_Datas = zeros(t_span+1,6);
for i = 1 : t_span+1
    file   = fopen(NameFile);
    HeaderLines = HeaderLines_start + (i-1)*5;
    line = textscan(file, '%f','HeaderLines',HeaderLines);
    line = line{1,1};
    % a = Semi-Major Axis ;  e = eccentricity ; i = inclination ; Om = RAAN
    % ; om = ArgP ; Theta = True Anomaly
    data = [line(10), line(1), line(3), line(4), line(5), line(9)];
    Set_Datas(i,:) = data;
    fclose(file);
end