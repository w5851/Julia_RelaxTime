using JSON3, SHA, Test
function readchecked(path)
    @assert bytes2hex(sha256(read(path)))==strip(read(path*".sha256",String))
    JSON3.read(read(path,String))
end
function verify(a,b)
    n=nchannels=nshells=0
    @testset "earlier export failure did not change the numerical results" begin
        for profile in ("cleymans2006","andronic2018"), i in 1:50
            f=joinpath("points",profile,"energy_"*lpad(i,3,"0")*".json")
            old,new=readchecked(joinpath(a,f)),readchecked(joinpath(b,f))
            @test old.profile_name==new.profile_name && old.sqrt_s_NN_GeV==new.sqrt_s_NN_GeV
            @test old.background==new.background && old.background_source_sha256==new.background_source_sha256
            @test old.ratios==new.ratios && old.failed_channel_origin==new.failed_channel_origin
            for c in (:pi_plus,:pi_minus,:K_plus,:K_minus)
                x=old.channels[c]; y=new.channels[c]
                for key in keys(x)
                    key==:elapsed_s && continue
                    @test x[key]==y[key]
                end
                nchannels+=1
                nshells+=length(x.rows)
            end
            n+=1
        end
    end
    println("Identical: points=",n,", channels=",nchannels,", retained shells=",nshells)
end
verify(ARGS...)

