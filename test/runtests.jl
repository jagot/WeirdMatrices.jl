using WeirdMatrices
using LinearAlgebra
using BandedMatrices
using SparseArrays
using Test

@testset "WeirdMatrices.jl" begin
    @testset "OneBlockMatrices" begin
        N = 7
        upper_block = Matrix(reshape(1:16, 4,4))
        A = OneBlockMatrix(upper_block, N, N)
        denseA = zeros(N, N)
        denseA[1:4,1:4] = upper_block

        for i = 1:N, j = 1:N
            @test A[i,j] == denseA[i,j]
        end
        @test A[1:5,3:7] == denseA[1:5,3:7]

        eye = Matrix{Int}(I, size(A))
        out = similar(eye)
        mul!(out, A, eye)
        @test out == Matrix(A)
        @test eye*A == Matrix(A)

        mA = -A
        @test mA isa OneBlockMatrix
        @test mA.block == -A.block

        @testset "Resultant OneBlockMatrix" begin
            o = ones(Int, N)
            D = Diagonal(o)
            T = Tridiagonal(o[2:end], 2o, 3o[2:end])
            sT = SymTridiagonal(1o, 2o[2:end])
            S = SkewTridiagonal(1:N-1)
            B = BandedMatrix(2 => 1:N-2, 3=>1:N-3)
            Bu = Bidiagonal(1:N, 1:N-1, 'U')
            Bl = Bidiagonal(1:N, 1:N-1, 'L')

            function case(A,ref)
                @test A isa OneBlockMatrix
                @test A == ref
            end

            case(A, A*D)
            case(A, D*A)

            case(T*A, Matrix(T)*Matrix(A))
            @test Matrix(T)*A == Matrix(T)*Matrix(A)

            case(A*T, Matrix(A)*Matrix(T))
            @test A*Matrix(T) == Matrix(A)*Matrix(T)

            case(T*A*T, Matrix(T)*Matrix(A)*Matrix(T))

            case(A*(T*A), Matrix(A)*Matrix(T)*Matrix(A))
            case((A*T)*A, Matrix(A)*Matrix(T)*Matrix(A))

            case((A*T)*T, Matrix(A)*Matrix(T)*Matrix(T))

            case((A*T)*A, Matrix(A)*Matrix(T)*Matrix(A))

            case(T*(T*A), Matrix(T)*Matrix(T)*Matrix(A))

            case(sT*A, Matrix(sT)*Matrix(A))
            case(A*sT, Matrix(A)*Matrix(sT))
            case((sT*A)*sT, Matrix(sT)*Matrix(A)*Matrix(sT))
            case((A*sT)*sT, Matrix(A)*Matrix(sT)*Matrix(sT))
            case((sT*A)*T, Matrix(sT)*Matrix(A)*Matrix(T))
            case((A*sT)*T, Matrix(A)*Matrix(sT)*Matrix(T))

            case(S*A, Matrix(S)*Matrix(A))

            case(B*A, Matrix(B)*Matrix(A))
            case(B*B*A, Matrix(B)*Matrix(B)*Matrix(A))
            case(B*A*B, Matrix(B)*Matrix(A)*Matrix(B))

            case(Bl*A, Matrix(Bl)*Matrix(A))
            case(Bl*(Bl*A), Matrix(Bl)*Matrix(Bl)*Matrix(A))
            case(Bl*A*Bl, Matrix(Bl)*Matrix(A)*Matrix(Bl))

            case(Bu*A, Matrix(Bu)*Matrix(A))
            case(Bu*(Bu*A), Matrix(Bu)*Matrix(Bu)*Matrix(A))
            case(Bu*A*Bu, Matrix(Bu)*Matrix(A)*Matrix(Bu))
        end

        @testset "Multiplication with arbitrary arrays" begin
            M = reshape(1.0:4N, N, 4)
            out = similar(M)
            mul!(out, A, M)
            @test out == Matrix(A)*M

            v = M[:,1]
            w = similar(v)
            mul!(w, A, v)
            @test w == Matrix(A)*v
        end
    end

    @testset "ColumnSparseMatrix" begin
        m,n = 10, 150
        u = rand(ComplexF64, m, 4)

        is = [2,4,10,6]
        A = ColumnSparseMatrix(m, n, u, is)
        @test issorted(A.col_indices)
        MA = Matrix(A)
        B = rand(ComplexF64, n, m)

        @test A*B ≈ MA*B

        C = rand(m, n)
        @test dot(A, C) ≈ dot(MA, C)
        @test dot(C, A) ≈ dot(C, MA)
        # display(@benchmark(dot(A,C)))
        # display(@benchmark(dot(MA,C)))

        @test dot(A,A) ≈ dot(MA,MA)
        # # Not as dramatic a difference as e.g. dot(A,C) vs dot(MA,C)
        # display(@benchmark(dot(A,A)))
        # display(@benchmark(dot(MA,MA)))

        CMA = ColumnSparseMatrix(MA)
        @test CMA isa ColumnSparseMatrix
        @test CMA == A

        BA = B*A
        @test BA isa ColumnSparseMatrix
        @test BA ≈ B*MA

        # display(@benchmark(B*A))
        # display(@benchmark(B*MA))AA = A'A

        AA = A'A
        @test AA isa SparseMatrixCSC
        @test AA ≈ MA'MA

        Ahalf = A/2
        @test Ahalf isa ColumnSparseMatrix
        @test Ahalf ≈ MA/2

        Atwice = A*2
        @test Atwice isa ColumnSparseMatrix
        @test Atwice ≈ MA*2
    end

    @testset "SkewTridiagonal" begin
        ev = [1.0, -2.0, 3.0, 0.5, 4.0]
        S = SkewTridiagonal(ev)
        M = Matrix(S)
        @test size(S) == (6,6)
        @test size(S, 1) == size(S, 2) == 6
        @test size(S, 3) == 1
        @test bandwidths(S) == (1,1)
        @test M == [i == j+1 ? ev[j] : (i+1 == j ? -ev[i] : 0.0) for i in 1:6, j in 1:6]
        @test M' == -M
        @test S[2,1] == 1.0 && S[1,2] == -1.0 && S[3,3] == 0.0
        @test_throws BoundsError S[7,1]
        @test diag(S) == zeros(6)
        @test diag(S, -1) == ev
        @test diag(S, 1) == -ev
        @test diag(S, 2) == zeros(4)
        @test_throws ArgumentError diag(S, 7)

        @test SkewTridiagonal(M) == S
        @test_throws ArgumentError SkewTridiagonal(M + I)
        @test_throws ArgumentError SkewTridiagonal(abs.(M))

        @test Matrix(transpose(S)) == transpose(M)
        @test Matrix(S') == M'
        @test Matrix(2S) == 2M
        @test Matrix(S*2) == 2M
        @test Matrix(S/2) == M/2
        @test Matrix(S + S) == 2M
        @test Matrix(S - 2S) == -M
        @test Matrix(-S) == -M

        Sc = SkewTridiagonal(ComplexF64.(ev) .* (1 + 2im))
        Mc = Matrix(Sc)
        @test Matrix(Sc') == Mc'
        @test copy(Sc') isa SkewTridiagonal
        @test Matrix(copy(Sc')) == Mc'
        @test Matrix(copy(transpose(Sc))) == transpose(Mc)
        @test Sc'*ones(6) ≈ Mc'*ones(6)
        # A purely imaginary skew-symmetric matrix is Hermitian
        Sh = SkewTridiagonal(im*ev)
        @test Matrix(copy(Sh')) == Matrix(Sh)

        @testset "Multiplication, $(T)" for T in (Float64, ComplexF64)
            x = randn(T, 6)
            X = randn(T, 6, 3)
            y = randn(T, 6)
            Y = randn(T, 6, 3)
            @test S*x ≈ M*x
            @test S*X ≈ M*X
            @test mul!(similar(x), S, x) ≈ M*x
            @test mul!(copy(y), S, x, 2.0, 3.0) ≈ 2M*x + 3y
            @test mul!(copy(Y), S, X, 2.0, -1.0) ≈ 2M*X - Y
            # β = 0: previous contents (here NaN) must be ignored
            @test mul!(fill(T(NaN), 6), S, x, 1.0, 0.0) ≈ M*x
            # α = 0: only scale the output
            @test mul!(copy(y), S, x, 0.0, 2.0) ≈ 2y
            @test mul!(fill(T(NaN), 6), S, x, 0.0, 0.0) == zeros(T, 6)
            @test_throws DimensionMismatch mul!(zeros(T, 5), S, x)
            @test_throws DimensionMismatch mul!(zeros(T, 6, 2), S, X)
        end

        # Degenerate sizes
        S1 = SkewTridiagonal(Float64[])
        @test size(S1) == (1,1)
        @test S1*[2.0] == [0.0]
    end

    @testset "BlockSparseDiagonal" begin
        d = Diagonal(randn(7))
        b1 = randn(2,2)
        b2 = randn(3,3)
        B = BlockSparseDiagonal(d, [b1, b2], [1, 4])
        M = Matrix(d)
        M[1:2,1:2] += b1
        M[4:6,4:6] += b2
        @test size(B) == (7,7)
        @test Matrix(B) ≈ M
        @test B[1,2] == b1[1,2]
        @test B[3,3] == d[3,3]
        @test B[3,4] == 0
        @test B[5,5] ≈ d[5,5] + b2[2,2]

        @test Matrix(2B) ≈ 2M
        @test Matrix(B*2) ≈ 2M
        @test Matrix(B/2) ≈ M/2

        x = randn(7)
        X = randn(7, 3)
        @test mul!(similar(x), B, x) ≈ M*x
        @test mul!(similar(X), B, X) ≈ M*X
        @test mul!(copy(x), B, x, 2.0, 0.5) ≈ 2M*x + 0.5x
        @test mul!(copy(X), B, X, 2.0, 0.5) ≈ 2M*X + 0.5X
        @test mul!(fill(NaN, 7), B, x, 1.0, 0.0) ≈ M*x
    end
end
