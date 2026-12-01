% XUFROMENTSMR2 Models the direct methane reforming reaction (CH4 + 2H2O <-> CO2 + 4H2)
% using the intrinsic kinetics of Xu & Froment (1989), AIChE J. 35(1), 88-96.
classdef XuFromentSMR2 < ChemicalReactionSubcomponent
    properties
        name = "DMR"
        stoichiometric_coefficients = dictionary("CH4", -1, "H2O", -2, "CO2", 1, "H2", 4)

        % Reaction enthalpy [J/mol] - polynomial of temperature [K]
        delta_Hr = [5.8534256e-16, -4.0231859e-12, 9.0118836e-09, 1.5082131e-06, -4.5042130e-02, 7.6875891e+01, 1.8680197e+05] + [5.6482180e-16, -5.2658946e-12, 2.0275294e-08, -4.0890552e-05, 4.3663334e-02, -1.2750480e+01, -4.0375831e+04]
        % Reaction change of standard Gibbs free energy [J/mol] - polynomial of temperature [K]
        delta_G0r = [-1.4519827e-15, 1.3162744e-11, -5.0767145e-08, 1.0830294e-04, -1.3547617e-01, -1.6089006e+02, 1.9994336e+05] + [8.7614500e-17, -5.0325980e-13, 4.3839200e-10, 3.6895200e-06, -1.4999006e-02, 5.0930060e+01, -4.2666152e+04]

        % Dependencies
        flow FlowComponent {mustBeScalarOrEmpty}
        energy EnergyComponent {mustBeScalarOrEmpty}

        % Standard Gibbs free energy polynomials of the SMR and WGS reactions used for the equilibrium constants [J/mol]
        G0_smr = [-1.4519827e-15, 1.3162744e-11, -5.0767145e-08, 1.0830294e-04, -1.3547617e-01, -1.6089006e+02, 1.9994336e+05]
        G0_wgs = [8.7614500e-17, -5.0325980e-13, 4.3839200e-10, 3.6895200e-06, -1.4999006e-02, 5.0930060e+01, -4.2666152e+04]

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
            eff_fact = 0.04;
            reaction_rate = eff_fact * obj.w_cat .* rates{3}; % [mol/(m^3*s)]
        end
    end
end
