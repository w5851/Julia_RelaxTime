using Test

@testset "Charged phase literature identifiers and escaped text" begin
    root=normpath(joinpath(@__DIR__,"..","..",".."))
    report=joinpath(root,"docs","analysis","relaxtime","charged_phase_literature_review_v1")
    for table in ("claim_ledger.csv","evidence_matrix.csv")
        rows=readlines(joinpath(report,"tables",table))[2:end]
        ids=[first(split(row,',')) for row in rows if !isempty(row)]
        @test length(unique(ids))==length(ids)
    end
    body=read(joinpath(report,"README.md"),String)
    @test !any(c->Int(c)<32 && !(c in ('\n','\r')),body)
    @test !occursin(r"\r(?!\n)",body)
end
