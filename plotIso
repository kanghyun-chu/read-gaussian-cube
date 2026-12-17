function plotIso( Cubes, isolevels , figN , show_bond)
% Isosurface visualization of Gaussian-cube struct object
%   Example)
%      plotIso( Cube, [-0.01, 0.01] )
%         This will create a two isosurfaces of level ±0.01 in a new figure.
%
%      plotIso( Cubes(1:8), [0.01, 0.1, 1], 100)
%         Cubes must be a struct array at least 8 elements in it.
%         This will create 8 figures from figure(100) to figure(107) with
%         three isosurfaces of level 0.01, 0.1, and 1.
%
% Tip: 
% Type in the codes below to synchronize the viewing angle of each image.
%  ax = findobj(groot, 'Type','axes');
%  hLink = linkprop( ax,  {'CameraPosition', 'CameraTarget', 'CameraUpVector', 'CameraViewAngle'});

arguments
    Cubes     struct
    isolevels double
    figN      double=0
    show_bond logical=true
end
% colormap is set to be "cool": cian to magenta
iso_clr = cool(numel(isolevels));

rad_rgb = load_Colorcode();

% Visualize each Gaussian-cube struct object
for N = 1:numel(Cubes)

    Cube = Cubes(N);

    if figN == 0 | mod(figN,1)~=0 % figN=0 or invalid value
        fig = figure;                    % Create new figure
    else
        fig = figure(N+(figN-1));        % Update figures from index figN
        clf(fig);
    end
    ax = axes("Parent",fig);
    hold(ax, "on");

    if isequal( size(Cube.resolution), [1,3])
        % Orthogonal Axes
        % Define Grid system. Array index ordering is ZYX
        [Z,Y,X] = ndgrid( Cube.axis_3 , Cube.axis_2 , Cube.axis_1);

    else
        % Non-orthogonal crystal axes
        U = size( Cube.axis_1,2 ); % Axis_1 step
        V = size( Cube.axis_2,2 ); %
        W = size( Cube.axis_3,2 ); %

        [w,v,u] = ndgrid(0:W-1,0:V-1,0:U-1);

        X = Cube.resolution(1,1)*u + Cube.resolution(2,1)*v + Cube.resolution(3,1)*w;
        Y = Cube.resolution(1,2)*u + Cube.resolution(2,2)*v + Cube.resolution(3,2)*w;
        Z = Cube.resolution(1,3)*u + Cube.resolution(2,3)*v + Cube.resolution(3,3)*w;

        % Origin at axis_1(:,1)
        X = X + Cube.axis_1(1,1);
        Y = Y + Cube.axis_1(2,1);
        Z = Z + Cube.axis_1(3,1);
        clear w v u
    end
    %% Draw Boundary Box
    bbox = [X(1,1,1),X(end,1,1),X(end,end,1),X(1,end,1),X(1,1,1),nan,X(1,1,end),X(end,1,end),X(end,end,end),X(1,end,end),X(1,1,end),nan,X(1,1,1),X(1,1,end),nan,X(1,end,1),X(1,end,end),nan,X(end,end,1),X(end,end,end),nan,X(end,1,1),X(end,1,end); ...
        Y(1,1,1),Y(end,1,1),Y(end,end,1),Y(1,end,1),Y(1,1,1),nan,Y(1,1,end),Y(end,1,end),Y(end,end,end),Y(1,end,end),Y(1,1,end),nan,Y(1,1,1),Y(1,1,end),nan,Y(1,end,1),Y(1,end,end),nan,Y(end,end,1),Y(end,end,end),nan,Y(end,1,1),Y(end,1,end); ...
        Z(1,1,1),Z(end,1,1),Z(end,end,1),Z(1,end,1),Z(1,1,1),nan,Z(1,1,end),Z(end,1,end),Z(end,end,end),Z(1,end,end),Z(1,1,end),nan,Z(1,1,1),Z(1,1,end),nan,Z(1,end,1),Z(1,end,end),nan,Z(end,end,1),Z(end,end,end),nan,Z(end,1,1),Z(end,1,end) ];
    line(ax, bbox(1,:), bbox(2,:), bbox(3,:),'Color',[0.5 0.5 0.5],'LineWidth',1 )

    %% Visualize Configuration
    Atom = Cube.config{:,1}; % Must be Integers
    Atom(Atom>=96) = 96;

    scatter3(ax, Cube.config{:,3}, Cube.config{:,4}, Cube.config{:,5}, ...
        rad_rgb(Atom,1).^2 *100, ... % Atom sizes
        rad_rgb(Atom,2:4), ... % Atom coloring
        'filled')
    grid on
    xlabel(ax,'X');
    ylabel(ax,'Y');
    zlabel(ax,'Z');
    title(ax,{Cube.title, Cube.subtitle})

    %% Visualize Bonds if show_bond = true(defualt)
    if show_bond
        Bond_lines = Find_Bonds(Cube.config, rad_rgb(:,1) );
        line(ax, Bond_lines(1,:), Bond_lines(2,:), Bond_lines(3,:), ...
            'Color','k','LineStyle','-','LineWidth',1.5);
    end

    %% Show Isosurface
    data = Cube.cubedat;
    a    = 1/(1+numel(isolevels)) ;
    for n = 1:numel(isolevels)
        iso = isolevels(n);

        p = isosurface( permute(X,[2,3,1]), ... % z,y,x-order to y,x,z-order for Matlab's isosurface function
            permute(Y,[2,3,1]), ...
            permute(Z,[2,3,1]), ...
            permute(data,[2,3,1]), iso);

        patch('Faces',p.faces,'Vertices',p.vertices, ...
            'FaceAlpha', a ,...
            'EdgeColor','none',...
            'FaceColor',iso_clr(n,:))
    end

    axis equal tight %vis3d
    view(ax,3);
    
end
end

%% Atomic Radii and Color codes from VESTA
function rad_rgb = load_Colorcode()
% rad_rgb(:,1)  = radii,
% rad_rgb(:,2:4)= RGB code
rad_rgb = ...
    [	0.46	1.00000	0.80000	0.80000	;... % H
    1.22	0.98907	0.91312	0.81091	;... % He
    1.57	0.52731	0.87953	0.4567	;... % Li
    1.12	0.37147	0.8459	0.48292	;... % Be
    0.81	0.1249	0.63612	0.05948	;... % B
    0.77	0.5043	0.28659	0.16236	;... % C
    0.74	0.69139	0.72934	0.9028	;... % N
    0.74	0.99997	0.01328	0.00	;... % O
    0.72	0.69139	0.72934	0.9028	;... % F
    1.60	0.99954	0.21788	0.71035	;... % Ne
    1.91	0.97955	0.86618	0.23787	;... % Na
    1.60	0.98773	0.48452	0.0847	;... % Mg
    1.43	0.50718	0.70056	0.84062	;... % Al
    1.18	0.10596	0.23226	0.98096	;... % Si
    1.10	0.75557	0.61256	0.76425	;... % P
    1.04	1.00	0.98071	0.00	;... % S
    0.99	0.19583	0.98828	0.01167	;... % Cl
    1.92	0.81349	0.99731	0.77075	;... % Ar
    2.35	0.63255	0.13281	0.96858	;... % K
    1.97	0.35642	0.58863	0.74498	;... % Ca
    1.64	0.71209	0.3893	0.67279	;... % Sc
    1.47	0.47237	0.79393	1.00	;... % Ti
    1.35	0.90	0.10	0.00	;... % V
    1.29	0.00	0.00	0.62	;... % Cr
    1.37	0.66148	0.03412	0.62036	;... % Mn
    1.26	0.71051	0.44662	0.00136	;... % Fe
    1.25	0.00	0.00	0.68666	;... % Co
    1.25	0.72032	0.73631	0.74339	;... % Ni
    1.28	0.1339	0.28022	0.86606	;... % Cu
    1.37	0.56123	0.56445	0.50799	;... % Zn
    1.53	0.62292	0.89293	0.45486	;... % Ga
    1.22	0.49557	0.43499	0.65193	;... % Ge
    1.21	0.45814	0.81694	0.34249	;... % As
    1.04	0.6042	0.93874	0.06122	;... % Se
    1.14	0.49645	0.19333	0.01076	;... % Br
    1.98	0.98102	0.75805	0.95413	;... % Kr
    2.50	1.00	0.00	0.60	;... % Rb
    2.15	0.00	1.00	0.15259	;... % Sr
    1.82	0.40259	0.59739	0.55813	;... % Y
    1.60	0.00	1.00	0.00	;... % Zr
    1.47	0.29992	0.70007	0.46459	;... % Nb
    1.40	0.70584	0.52602	0.68925	;... % Mo
    1.35	0.80574	0.68699	0.79478	;... % Tc
    1.34	0.81184	0.72113	0.68089	;... % Ru
    1.34	0.80748	0.82205	0.67068	;... % Rh
    1.37	0.75978	0.76818	0.72454	;... % Pd
    1.44	0.72032	0.73631	0.74339	;... % Ag
    1.52	0.95145	0.12102	0.86354	;... % Cd
    1.67	0.84378	0.50401	0.73483	;... % In
    1.58	0.60764	0.56052	0.72926	;... % Sn
    1.41	0.84627	0.51498	0.31315	;... % Sb
    1.37	0.67958	0.63586	0.32038	;... % Te
    1.33	0.55914	0.122	0.54453	;... % I
    2.18	0.60662	0.63218	0.97305	;... % Xe
    2.72	0.05872	0.99922	0.72578	;... % Cs
    2.24	0.11835	0.93959	0.17565	;... % Ba
    1.88	0.3534	0.77057	0.28737	;... % La
    1.82	0.82055	0.99071	0.02374	;... %
    1.82	0.9913	0.88559	0.02315	;...
    1.82	0.98701	0.5556	0.02744	;...
    1.81	0	0	0.96	;...
    1.81	0.99042	0.02403	0.49195	;...
    2.06	0.98367	0.03078	0.83615	;...
    1.79	0.75325	0.01445	1	;...
    1.77	0.44315	0.01663	0.99782	;...
    1.77	0.1939	0.02374	0.99071	;...
    1.76	0.02837	0.25876	0.98608	;...
    1.75	0.28688	0.45071	0.23043	;...
    1.00	0	0	0.88	;...
    1.94	0.15323	0.99165	0.95836	;...
    1.72	0.15097	0.99391	0.71032	;...
    1.59	0.70704	0.70552	0.3509	;...
    1.47	0.71952	0.60694	0.33841	;...
    1.41	0.55616	0.54257	0.50178	;...
    1.37	0.70294	0.69401	0.55789	;...
    1.35	0.78703	0.69512	0.47379	;...
    1.36	0.78975	0.81033	0.45049	;...
    1.39	0.79997	0.77511	0.75068	;...
    1.44	0.99628	0.70149	0.22106	;...
    1.55	0.8294	0.72125	0.79823	;...
    1.71	0.58798	0.53854	0.42649	;...
    1.75	0.32386	0.32592	0.35729	;...
    1.82	0.82428	0.18732	0.97211	;...
    1.77	0	0	1	;...
    0.62	0	0	1	;...
    0.80	1	1	0	;...
    1.00	0	0	0	;...
    2.35	0.42959	0.66659	0.34786	;...
    2.03	0.39344	0.62101	0.45034	;...
    1.80	0.14893	0.99596	0.47106	;...
    1.63	0.16101	0.98387	0.20855	;...
    1.56	0.47774	0.63362	0.66714	;...
    1.56	0.3	0.3	0.3	;...
    1.64	0.3	0.3	0.3	;...
    1.73	0.3	0.3	0.3	;...
    0.8	0.3	0.3	0.3	];
end
%% Find bonds and create the coordinates for bonding-lines.
function Bonds_xyz = Find_Bonds(Config_Table , atom_radii )
b0 = 1; % Put 0.527... if the Config is in Bohr unit

N_atoms = size(Config_Table,1);

Bonds_xyz = nan(3,1);

for a1 = 1:N_atoms-1
    r1 = b0 * atom_radii( Config_Table{a1,1} );
    pos_1 = Config_Table{a1,3:5};

    % Vectorized code
    a2s = a1+1:size(Config_Table,1);
    r2s = b0 * atom_radii( Config_Table{a2s,1} );
    pos_2s = Config_Table{a2s,3:5};

    r_threshold = (r1 + r2s)*1.15; % safty factor of +15%
    R12 = sqrt( sum( (pos_2s - pos_1).^2 ,2) );

    bonded = r_threshold > R12;
    bonded = reshape(bonded, 1,[]); % as a row

    for a2 = a1 + find(bonded) % Add a1 for counting in index shifting due to > a1+1:size(Config_Table,1)
        pos_2 = Config_Table{a2,3:5};
        Bonds_xyz = [Bonds_xyz,pos_1(:),pos_2(:), nan(3,1)];
    end
end

Bonds_xyz = Bonds_xyz(:,2:end-1); % Truncate first,last nan-column

end
