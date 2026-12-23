#include <sys/wait.h>
#include <unistd.h>
#include <sys/resource.h>
#include "examples.h"
#include <fstream>
#include <iomanip>

int main()
{
    Context ctx(16,53,24,6,12,6,128,0,64,3.2);
    if(ctx.L!=24 || ctx.K!=6 || ctx.gamma!=6 || ctx.dNum!=4 || ctx.blockLen!=5) return 11;
    cout << "N=" << ctx.N << " L=" << ctx.L << " logp=" << ctx.logp << " h=" << ctx.h << " sigma=" << ctx.sigma << " K=" << ctx.K << " T=" << ctx.T << " gamma=" << ctx.gamma << endl;
    for (auto &chain : {ctx.qVec, ctx.pVec, ctx.tVec}) {
        for (auto x : chain) cout << x << " ";
        cout << endl;
    }
    SecretKey key(ctx);
    Scheme scheme(key, ctx);
    scheme.AddConjKey(key);
    EvalModPoly poly;
    EncodingMatrix matrix(key, scheme);
    Bootstrapper boot(ctx, scheme, key, poly, matrix);
    vector<complex<double>> input(ctx.Nh);
    for (long i = 0; i < ctx.Nh; ++i) input[i] = (i % 10) / 10.0;
    Ciphertext source = scheme.Encrypt(input.data(),ctx.Nh,2);
    cout << setprecision(15) << "input scale=" << source.scale << endl;
    cout << "N=" << ctx.N << " slots=" << ctx.Nh << " levels=" << source.l << endl;
    auto before = scheme.Decrypt(key, source);
    vector<complex<double>> initial(before,before+ctx.Nh);
    delete[] before;
    long double peak=0, sumsq=0;
    for (long i=0;i<ctx.Nh;i++) {
        const long double err=abs(initial[i]-input[i]);
        if(!isfinite(err)) return 6;
        peak=max(peak,err);
        sumsq+=err*err;
    }
    cout << "pre max=" << peak << " rms=" << sqrt(sumsq/ctx.Nh) << endl;
    cout << "FFT enc layers=" << matrix.mParamsEnc[1] << " rem=" << matrix.mParamsEnc[2] << endl;
    for (int round = 0; round < 4; ++round) {
        if (round) {
            const auto pid=fork();
            if (pid<0) return 8;
            if (pid>0) {
                int outcome=0;
                struct rusage usage{};
                if (wait4(pid,&outcome,0,&usage)!=pid || !WIFEXITED(outcome) || WEXITSTATUS(outcome)) return 9;
                cout << "child peak KiB=" << usage.ru_maxrss << endl;
                continue;
            }
        }
        cout << "starting round=" << round << endl;
        Ciphertext ct(source);
        const auto keys = scheme.leftRotKeyMap.size();
        const auto start = chrono::steady_clock::now();
        boot.BootStrapping(ct);
        const auto elapsed = chrono::steady_clock::now() - start;
        if (round && keys != scheme.leftRotKeyMap.size()) return 5;
        cout << "rotation keys=" << scheme.leftRotKeyMap.size() << endl;
        auto decoded = scheme.Decrypt(key, ct);
        long double worst = 0, sum = 0, delta = 0, sqdelta = 0;
        for (long i = 0; i < ctx.Nh; ++i) {
            const long double err = abs(decoded[i] - input[i]);
            if (!isfinite(err)) return 4;
            worst = max(worst, err);
            sum += err * err;
            const long double change = abs(decoded[i] - initial[i]);
            delta = max(delta,change);
            sqdelta += change*change;
        }
        cout << "post-pre max=" << delta << " rms=" << sqrt(sqdelta/ctx.Nh) << " output scale=" << ct.scale << endl;
        delete[] decoded;
        cout << setprecision(12) << "online," << round << ','
             << chrono::duration<double>(elapsed).count() << ',' << worst << ','
             << sqrt(sum / ctx.Nh) << ',' << ct.l << endl;
        if (round) _exit(0);
    }
}
