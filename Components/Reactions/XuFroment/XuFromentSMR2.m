% XUFROMENTSMR2 Models the overall reforming reaction (CH4 + 2H2O <-> CO2 + 4H2)
% using the intrinsic kinetics of Xu & Froment (1989), AIChE J. 35(1), 88-96.
classdef XuFromentSMR2 < ChemicalReactionSubcomponent
    properties
        name = "XF_SMR2"
        stoichiometric_coefficients = dictionary("CH4", -1, "H2O", -2, "CO2", 1, "H2", 4)

        % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_Hr = [-1.515651567024407e-09, 1.538155721897593e-05, -0.055034658100429, 80.715671242009880, 1.861716447722712e+05] + [2.563977875923532e-09, -1.163445257819235e-05, 0.017949454968009, -1.182340818199378, -4.247549893130190e+04]
        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
        delta_G0r = [-5.726839566673235e-09, 3.112077001090684e-05, -0.064421568253950, -1.945144894332013e+02, 2.063669814811843e+05] + [-9.567496942495305e-10, 6.090518653514345e-06, -0.017527727943031, 52.367574548268806, -4.299681949526121e+04]

        % Dependencies
        flow FlowComponent {mustBeScalarOrEmpty}
        energy EnergyComponent {mustBeScalarOrEmpty}

        % Standard Gibbs free energy polynomials of the SMR and WGS reactions used for the equilibrium constants [J/mol]
        G0_smr = [-5.726839566673235e-09, 3.112077001090684e-05, -0.064421568253950, -1.945144894332013e+02, 2.063669814811843e+05]
        G0_wgs = [-9.567496942495305e-10, 6.090518653514345e-06, -0.017527727943031, 52.367574548268806, -4.299681949526121e+04]

        w_cat (:,:) double      % Catalyst density [g/m^3]
    end

    methods
        % Constructor
        function obj = XuFromentSMR2(species_manager, flow, energy, w_cat, tol, relaxation_factor)
            arguments
                species_manager (1,1) SpeciesManagerComponent
                flow (1,1) FlowComponent
                energy (1,1) EnergyComponent
                w_cat (:,:) double
                tol (1,1) double {mustBeNonnegative} % Convergence criteria [-]
                relaxation_factor (1,1) % Relaxation factor [-]
            end
            obj = obj@ChemicalReactionSubcomponent(species_manager, tol, relaxation_factor);

            obj.flow = flow;
            obj.energy = energy;
            obj.w_cat = w_cat;
        end

        % Calculates the reaction rate using current properties
        function reaction_rate = calculate_reaction_rate(obj)
            % R = w_cat * r [mol/(m^3*s)], r - rate per catalyst mass [mol/(g*s)]
            % The three Xu & Froment rates share the same denominator and are evaluated together
            % Required species: CH4, H2O, CO, CO2, H2
            [r1, r2, r3] = KineticsUtils.xu_froment_rates(obj.species_manager, obj.flow, obj.energy, obj.G0_smr, obj.G0_wgs);
            rates = {r1, r2, r3};
            reaction_rate = obj.w_cat .* rates{3}; % [mol/(m^3*s)]
        end
    end
end
