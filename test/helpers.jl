# Shared canonical test models (Cone Spring & 6-group coastal marine food web).

function make_cone_spring_network()
    # Tilly (1968) / Ulanowicz (1986) Cone Spring 5-compartment flow network (kcal m^-2 yr^-1).
    # Order matches NetIndices::Conesprings: Plants, Detritus, Bacteria, Det.Feeders, Carnivores.
    F = Float64[0.0 8881.0 0.0 0.0 0.0;
                0.0 0.0 5205.0 2309.0 0.0;
                0.0 1600.0 0.0 75.0 0.0;
                0.0 200.0 0.0 0.0 370.0;
                0.0 167.0 0.0 0.0 0.0]
    IN = Float64[11184.0, 635.0, 0.0, 0.0, 0.0]
    EX = Float64[300.0, 860.0, 255.0, 0.0, 0.0]
    R = Float64[2003.0, 3109.0, 3275.0, 1814.0, 203.0]
    names = [:Plants, :Detritus, :Bacteria, :Det_Feeders, :Carnivores]
    living = Bool[true, false, true, true, true]
    return FlowNetwork(F, IN, EX, R; names, living)
end

function make_coastal_ecopath_model(; landings_scale::Real=1.0,
                                    forage_landings_scale::Real=1.0)
    groups = [EcopathGroup(:phytoplankton; role=:producer, biomass=12.0, pb=90.0),
              EcopathGroup(:zooplankton; role=:consumer, biomass=5.0, pb=25.0, qb=90.0,
                           gs=0.2),
              EcopathGroup(:forage_fish; role=:consumer, biomass=6.0, pb=2.4, qb=10.0,
                           gs=0.2),
              EcopathGroup(:demersal_fish; role=:consumer, biomass=3.5, pb=0.85, qb=4.0,
                           gs=0.2),
              EcopathGroup(:apex_predators; role=:consumer, biomass=0.6, pb=0.35, qb=2.0,
                           gs=0.2),
              EcopathGroup(:detritus; role=:detritus, biomass=40.0)]
    diet = Float64[0.00 0.00 0.00 0.00 0.00 0.00;
                   0.88 0.00 0.00 0.00 0.00 0.12;
                   0.15 0.77 0.00 0.00 0.00 0.08;
                   0.00 0.22 0.58 0.00 0.00 0.20;
                   0.00 0.00 0.48 0.52 0.00 0.00;
                   0.00 0.00 0.00 0.00 0.00 0.00]
    landings = Float64(landings_scale) .* Float64[0.00 0.00;
                                                  0.00 0.00;
                                                  2.40 * Float64(forage_landings_scale) 0.10 * Float64(forage_landings_scale);
                                                  0.05 0.85;
                                                  0.02 0.04;
                                                  0.00 0.00]
    discards = Float64[0.00 0.00;
                       0.00 0.00;
                       0.15 0.05;
                       0.02 0.08;
                       0.01 0.01;
                       0.00 0.00]
    return EcopathModel(groups, diet; landings, discards,
                        fleet_names=[:pelagic_fleet, :demersal_fleet])
end
