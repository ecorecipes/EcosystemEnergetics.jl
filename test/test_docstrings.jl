# Every exported name owned by EcosystemEnergetics has a docstring, zero reserved
# ecosystem names are defined, and zero methods contain a Core.Box closure.
function owned_undocumented(M; allow = Symbol[])
    return filter(
        n -> Base.which(M, n) === M && n ∉ allow,
        Base.Docs.undocumented_names(M)
    )
end

@testset "docstrings on every exported name and ADR 0009 hygiene" begin
    @test isempty(owned_undocumented(EcosystemEnergetics))
    @test length(names(EcosystemEnergetics)) >= 60
    for reserved in (
            :regret, :regrets, :compose, :otimes, :id, :mcopy, :delete, :braid,
            :dom, :codom,
        )
        @test reserved ∉ names(EcosystemEnergetics)
        @test !isdefined(EcosystemEnergetics, reserved)
    end
end

@testset "no closure writes to a captured variable (zero Core.Box)" begin
    boxed = String[]
    for name in names(EcosystemEnergetics; all = true)
        isdefined(EcosystemEnergetics, name) || continue
        f = getfield(EcosystemEnergetics, name)
        f isa Function || continue
        for method in methods(f)
            method.module === EcosystemEnergetics || continue
            code = try
                Base.uncompressed_ir(method)
            catch
                continue
            end
            for statement in code.code
                statement isa Expr && statement.head === :(=) || continue
                target = statement.args[1]
                target isa Core.SlotNumber || continue
                occursin("Core.Box", string(statement.args[2])) || continue
                push!(
                    boxed,
                    string(
                        method.name, " (", basename(string(method.file)), ":",
                        method.line, "): ", code.slotnames[target.id]
                    )
                )
            end
        end
    end
    @test isempty(unique(boxed))
    isempty(boxed) || foreach(println, sort(unique(boxed)))
end
