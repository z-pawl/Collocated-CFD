% NONUNIFORMFIXEDFLUXBOUNDARY Neumann-type boundary with prescribed inward flux, set per face.
%   q_in = -D * dphi/dn, where n is the inward-pointing normal
%   (n = orientation * e_dir, i.e. orientation = dot(n_inward, e_axis)).
%
%   Each boundary face has its own flux, given in add_boundary_face and stored
%   in flux_x / flux_r (same ordering as the face index lists).
%
%   The diffusion coefficient D (e.g. thermal conductivity k) is supplied as a
%   function handle with no arguments returning the full cell-centred field
%   (size == grid.sz). It is evaluated every time coefficients are applied, so
%   D may depend on the current solution state. At the boundary D is taken from
%   the adjacent in-domain cell (zero-gradient assumption).
classdef NonUniformFixedFluxBoundary < IBoundaryType
    properties
        grid Grid2D {mustBeScalarOrEmpty}
        diffusion_coefficient_fun (1,1) function_handle = @() 0 % @() -> array of size grid.sz

        % Prescribed inward flux per face [field_flux_unit] (e.g. W/m^2)
        flux_x (:,1) double
        flux_r (:,1) double

        % Linearized face indices
        lin_ind_x_p1 (:,1) double % x face, page 1 (i,j,1)
        lin_ind_x_p2 (:,1) double % x face, page 2 (i,j,2)
        lin_ind_x_p3 (:,1) double % x face, page 3 (i,j,3)

        lin_ind_r_p1 (:,1) double % r face, page 1 (i,j,1)
        lin_ind_r_p2 (:,1) double % r face, page 2 (i,j,2)
        lin_ind_r_p3 (:,1) double % r face, page 3 (i,j,3)

        % Adjacent in-domain cell data (used to evaluate D and the half-cell width)
        cell_ind_x (:,1) double     % linear index into grid.sz of the adjacent cell
        cell_ind_r (:,1) double
        half_width_x (:,1) double   % cell width / 2 of the adjacent cell
        half_width_r (:,1) double
        orientation_x (:,1) double  % +/-1 per face
        orientation_r (:,1) double

        % Static coefficients (independent of D and flux): cell selection
        bd_val_x_p1 (:,1) double
        bd_val_x_p2 (:,1) double
        bd_val_r_p1 (:,1) double
        bd_val_r_p2 (:,1) double
        % Normal derivative pages 1 and 2 are always zero.
    end
    methods
        function obj = NonUniformFixedFluxBoundary(name, grid, diffusion_coefficient_fun)
            arguments
                name (1,1) string
                grid (1,1) Grid2D
                diffusion_coefficient_fun (1,1) function_handle
            end
            obj.name = name;
            obj.grid = grid;
            obj.diffusion_coefficient_fun = diffusion_coefficient_fun;
        end

        function add_boundary_face(obj, direction, face_index, orientation, flux)
            % orientation = +1: adjacent cell is on the + side of the face (index i / j),
            %               inward normal points in +direction.
            % orientation = -1: adjacent cell is on the - side of the face (index i-1 / j-1),
            %               inward normal points in -direction.
            % flux: inward flux through this face (positive = into the domain).
            arguments
                obj
                direction (1,1) string
                face_index (1,2) double
                orientation (1,1) double
                flux (1,1) double
            end

            if orientation ~= -1 && orientation ~= 1
                error("The orientation has to be either -1 or 1");
            end

            switch direction
                case "x"
                    if (1 > face_index(1) || face_index(1) > obj.grid.sz(1)+1) || (1 > face_index(2) || face_index(2) > obj.grid.sz(2))
                        error("Provided face index is out of bounds");
                    end
                    i = face_index(1);
                    j = face_index(2);
                    if (orientation == 1 && i > obj.grid.sz(1)) || (orientation == -1 && i < 2)
                        error("No in-domain cell adjacent to the face for the given orientation");
                    end

                    % Linearizing the face index
                    sz = obj.grid.sz + [1 0];
                    lin_ind = sub2ind(sz, i, j);
                    obj.lin_ind_x_p1(end+1,1) = lin_ind;
                    obj.lin_ind_x_p2(end+1,1) = lin_ind + prod(sz);
                    obj.lin_ind_x_p3(end+1,1) = lin_ind + 2 * prod(sz);

                    % Adjacent cell
                    if orientation == 1
                        ci = i;
                    else
                        ci = i - 1;
                    end
                    dx = obj.grid.dx(:,1);
                    obj.cell_ind_x(end+1,1) = sub2ind(obj.grid.sz, ci, j);
                    obj.half_width_x(end+1,1) = dx(ci) / 2;
                    obj.orientation_x(end+1,1) = orientation;
                    obj.flux_x(end+1,1) = flux;

                    % Static boundary value coefficients (cell selection)
                    if orientation == 1
                        obj.bd_val_x_p1(end+1,1) = 0;
                        obj.bd_val_x_p2(end+1,1) = 1;
                    else
                        obj.bd_val_x_p1(end+1,1) = 1;
                        obj.bd_val_x_p2(end+1,1) = 0;
                    end
                case "r"
                    if (1 > face_index(1) || face_index(1) > obj.grid.sz(1)) || (1 > face_index(2) || face_index(2) > obj.grid.sz(2)+1)
                        error("Provided face index is out of bounds");
                    end
                    i = face_index(1);
                    j = face_index(2);
                    if (orientation == 1 && j > obj.grid.sz(2)) || (orientation == -1 && j < 2)
                        error("No in-domain cell adjacent to the face for the given orientation");
                    end

                    % Linearizing the face index
                    sz = obj.grid.sz + [0 1];
                    lin_ind = sub2ind(sz, i, j);
                    obj.lin_ind_r_p1(end+1,1) = lin_ind;
                    obj.lin_ind_r_p2(end+1,1) = lin_ind + prod(sz);
                    obj.lin_ind_r_p3(end+1,1) = lin_ind + 2 * prod(sz);

                    % Adjacent cell
                    if orientation == 1
                        cj = j;
                    else
                        cj = j - 1;
                    end
                    dr = obj.grid.dr(1,:);
                    obj.cell_ind_r(end+1,1) = sub2ind(obj.grid.sz, i, cj);
                    obj.half_width_r(end+1,1) = dr(cj) / 2;
                    obj.orientation_r(end+1,1) = orientation;
                    obj.flux_r(end+1,1) = flux;

                    % Static boundary value coefficients (cell selection)
                    if orientation == 1
                        obj.bd_val_r_p1(end+1,1) = 0;
                        obj.bd_val_r_p2(end+1,1) = 1;
                    else
                        obj.bd_val_r_p1(end+1,1) = 1;
                        obj.bd_val_r_p2(end+1,1) = 0;
                    end
                otherwise
                    error("Provided direction has to be a name of one of the directions, either 'x' or 'r'");
            end
        end

        function [coeffs_x, coeffs_r] = apply_boundary_condition_value(obj, coeffs_x, coeffs_r)
            % Boundary value = phi_cell - (dphi/dn)*h/2, with dphi/dn = -q/D
            [val_p3_x, ~, val_p3_r, ~] = obj.compute_constant_terms();

            % X faces
            coeffs_x(obj.lin_ind_x_p1) = obj.bd_val_x_p1;
            coeffs_x(obj.lin_ind_x_p2) = obj.bd_val_x_p2;
            coeffs_x(obj.lin_ind_x_p3) = val_p3_x;

            % R faces
            coeffs_r(obj.lin_ind_r_p1) = obj.bd_val_r_p1;
            coeffs_r(obj.lin_ind_r_p2) = obj.bd_val_r_p2;
            coeffs_r(obj.lin_ind_r_p3) = val_p3_r;
        end

        function [coeffs_x, coeffs_r] = apply_boundary_condition_normal_derivative(obj, coeffs_x, coeffs_r)
            % Derivative along the coordinate axis = orientation * dphi/dn
            [~, der_p3_x, ~, der_p3_r] = obj.compute_constant_terms();

            % X faces
            coeffs_x(obj.lin_ind_x_p1) = 0;
            coeffs_x(obj.lin_ind_x_p2) = 0;
            coeffs_x(obj.lin_ind_x_p3) = der_p3_x;

            % R faces
            coeffs_r(obj.lin_ind_r_p1) = 0;
            coeffs_r(obj.lin_ind_r_p2) = 0;
            coeffs_r(obj.lin_ind_r_p3) = der_p3_r;
        end

        function converted_bd = convert_into_correction_boundary(obj)
            % Homogeneous version (zero flux on every face): all constant terms vanish.
            converted_bd = obj.copy();
            converted_bd.flux_x(:) = 0;
            converted_bd.flux_r(:) = 0;
        end
    end

    methods (Access = private)
        function [val_p3_x, der_p3_x, val_p3_r, der_p3_r] = compute_constant_terms(obj)
            % Constant (page 3) terms for value and axis-direction derivative,
            % evaluated with the current diffusion coefficient field.
            if ~any(obj.flux_x) && ~any(obj.flux_r)
                % Homogeneous case (also correction boundaries): no need to evaluate D
                val_p3_x = zeros(size(obj.cell_ind_x));
                der_p3_x = val_p3_x;
                val_p3_r = zeros(size(obj.cell_ind_r));
                der_p3_r = val_p3_r;
                return
            end

            D = obj.diffusion_coefficient_fun();
            if ~isequal(size(D), obj.grid.sz)
                error("diffusion_coefficient_fun must return an array of size grid.sz");
            end

            % Inward-normal derivative from q = -D * dphi/dn, per face
            dn_x = -obj.flux_x ./ D(obj.cell_ind_x);
            dn_r = -obj.flux_r ./ D(obj.cell_ind_r);

            val_p3_x = -dn_x .* obj.half_width_x;
            der_p3_x = obj.orientation_x .* dn_x;
            val_p3_r = -dn_r .* obj.half_width_r;
            der_p3_r = obj.orientation_r .* dn_r;
        end
    end
end