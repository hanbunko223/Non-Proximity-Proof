// zkGPT, MIT. See LICENSE.zkGPT.
template <typename T>
class ThreadSafeQueue {
public:
    ThreadSafeQueue() {}

    void Push(T value) {
        unique_lock<mutex> lock(mutex_);
        queue_.push(value);
        lock.unlock();
        condition_variable_.notify_one();
    }

    bool TryPop(T& value) {
        lock_guard<mutex> lock(mutex_);
        if (queue_.empty()) {
            return false;
        }
        value = queue_.front();
        queue_.pop();
        return true;
    }

    void WaitPop(T& value) {
        unique_lock<mutex> lock(mutex_);
        condition_variable_.wait(lock, [this] { return !queue_.empty(); });
        value = queue_.front();
        queue_.pop();
    }

    bool Empty() const {
        lock_guard<mutex> lock(mutex_);
        return queue_.empty();
    }
    int Size() const {
        lock_guard<mutex> lock(mutex_);
        return queue_.size();
    }
    void Clear()
    {
        lock_guard<mutex> lock(mutex_);
        queue_={};
    }

private:
    mutable mutex mutex_;
    queue<T> queue_;
    condition_variable condition_variable_;
};

void initHalfTable(vector<F> &beta_f, vector<F> &beta_s, const vector<F>::const_iterator &r, const F &init, u32 first_half, u32 second_half) {
    beta_f.at(0) = init;
    beta_s.at(0) = F(1);
    for (u32 i = 0; i < first_half; ++i)
    {
        for (u32 j = 0; j < (1ULL << i); ++j)
        {
            auto tmp = beta_f.at(j) * r[i];
            beta_f.at(j | (1ULL << i)) = tmp;
            beta_f.at(j) = beta_f[j] - tmp;
        }
    }
    for (u32 i = 0; i < second_half; ++i) {
        for (u32 j = 0; j < (1ULL << i); ++j) {
            auto tmp = beta_s[j] * r[(i + first_half)];
            beta_s[j | (1ULL << i)] = tmp;
            beta_s[j] = beta_s[j] - tmp;
        }
    }
}

Fr* range_proof_get_eq(Fr*r, int l)
{
    Fr* eq=new Fr[1<<l];
    eq[0]=1-r[0];
    eq[1]=r[0];
    for(int i=2;i<=l;i++)
    {
        for(int j=(1<<i)-1;j>=0;j--)
        {
            if(j&(1<<(i-1)))
                eq[j]=eq[j-(1<<(i-1))]*r[i-1];
            else
                eq[j]=eq[j]*(1-r[i-1]);
        }
    }
    return eq;
}

Fr poly_eval(Fr x0,Fr x1,Fr x2,Fr x3,Fr u)  //lagrange poly for degree 3
{
    Fr y=1/Fr(6)*((-x0)*(u-1)*(u-2)*(u-3)+3*x1*u*(u-2)*(u-3)-3*x2*u*(u-1)*(u-3)+x3*u*(u-1)*(u-2));
    return y;
}

__int128 convert(Fr x)
{
    int sign=0;
    Fr abs;
    if(x.isNegative())
    {
        sign=1;
        abs=-x;
    }
    else
        abs=x;

    uint8_t bf[16]={0};	 //64 bit
    int size=abs.getLittleEndian(bf,16);
    need(size>=1 && size<=10,"signed MSM range");
    ll V=0;
    for(int j=size-1;j>=0;j--)
        V=V*256+bf[j];
    if(sign)
        V=-V;
    return V;
}

G1 compute_RT(const Fr *w, Fr *R, int rownum, int colnum, G1 *g, Fr *&ret) // L is row number length
{
    Fr *res = new Fr[colnum];
    for (int i = 0; i < colnum; i++)
        res[i] = 0;

    auto start = std::chrono::high_resolution_clock::now();

    // Define the number of threads
    const int num_threads = workers;
    std::vector<std::thread> threads;
    std::mutex res_mutex;

    auto worker = [&](int start_col, int end_col) {
        Fr *local_res = new Fr[colnum]; // Thread-local result storage
        for (int i = start_col; i < end_col; i++)
            local_res[i] = 0;

        for (int j = start_col; j < end_col; j++) {
            for (int i = 0; i < rownum; i++) {
                if (!w[j + i * colnum].isZero()) {
                    local_res[j] += R[i] * w[j + i * colnum];
                }
            }
        }

        // Merge local results into global result
        std::lock_guard<std::mutex> guard(res_mutex);
        for (int j = start_col; j < end_col; j++) {
            res[j] += local_res[j];
        }

        delete[] local_res; // Free thread-local storage
    };

    // Split columns into chunks for each thread
    int chunk_size = (colnum + num_threads - 1) / num_threads;
    for (int t = 0; t < num_threads; t++) {
        int start_col = t * chunk_size;
        int end_col = std::min(start_col + chunk_size, colnum);
        if (start_col < colnum) { // Avoid starting threads if no work is left
            threads.emplace_back(worker, start_col, end_col);
        }
    }

    // Join threads
    for (auto &th : threads) {
        if (th.joinable())
            th.join();
    }

    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end - start;
    // Commit the result
    G1 comm = perdersen_commit(g, res, colnum);
    ret = res;
    return comm;
}

// Adapted from security-Anonymous/zkGPT, release 8fcde848 (MIT).
// See LICENSE.zkGPT. port.py includes source excerpts from
// the checked upstream files ahead of these wrappers in namespace zk.

// Use the same work queue for each invocation, with joined workers.
// A fresh queue belongs to each call. No polling or detached lifetimes.
template<class Fn> static void queued(int count, Fn fn) {
    ThreadSafeQueue<int> queue;
    for(int i=0;i<count;++i) queue.Push(i);
    vector<thread> pool;
    for (int j=0;j<workers;j++) pool.emplace_back([&,j] {
        int i;
        while(queue.TryPop(i)) fn(j,i);
    });
    for(auto& t:pool) t.join();
}

// utils.cpp, one-point overload of initBetaTable.
static Col betaTable(Slice point,F scale=F(1)) {
    const int bits=point.size(), first=bits/2, second=bits-first;
    Col p(point.begin(),point.end()),lo(1<<first),hi(1<<second),out(1<<bits);
    initHalfTable(lo,hi,p.cbegin(),scale,first,second);
    auto fill=[&](int a,int b) {
        for(int i=a;i<b;++i) out[i]=lo[i&((1<<first)-1)]*hi[i>>first];
    };
    if(bits<15 || workers==1) fill(0,1<<bits);
    else {
        int len=(1<<bits)/1024;
        queued(1024,[&](int,int j){fill(j*len,(j+1)*len);});
    }
    return out;
}
static Col rangeTable(Slice point) {
    if(point.empty()) return {F(1)};
    Col p(point.begin(),point.end());
    unique_ptr<F[]> values(range_proof_get_eq(p.data(),p.size()));
    return Col(values.get(),values.get()+(1<<point.size()));
}

// Five signed 16-bit windows as in hyrax.cpp. Keep the cap at eight
// threads and the checked integer extent of the existing 48-bit inputs.
static vector<Point> arithmeticRows(Slice values,int w) {
    int h=values.size()/w;
    vector<Point> rows(h);
    vector<ll> inputs(values.size());
    for(size_t i=0;i<values.size();i++) inputs[i]=convert(values[i]);
    vector<vector<Point>> storage(workers);
    for(auto& W:storage) {
        W.resize(COMM_OPT_MAX*block_num);
        for(auto& p:W) p.clear();
    }
    queued(h,[&](int j,int i){
        rows[i]=perdersen_commit(generators.data(),inputs.data()+i*w,w,storage[j].data());
    });
    return rows;
}
// hyrax_rp.cpp general row layout and task queue. VeriRAG §7.1 calls
// for direct products, not the grouped repeated-value version of zkGPT.
static vector<Point> lookupRows(Slice values,int w) {
    int h=values.size()/w;
    vector<Point> rows(h);
    queued(h,[&](int,int j){
        Col f(w);
        for(int i=0;i<w;i++) f[i]=values[i*h+j];
        rows[j]=direct(f);
    });
    return rows;
}
static void foldBases(vector<Point>& gp,vector<Point>& g,F inv,F c,bool lookup) {
    int m=gp.size();
    auto fold=[&](int i){gp[i]=g[i]*inv+g[i+m]*c;};
    if(lookup) {
        #pragma omp parallel for
        for(int i=0;i<m;++i) fold(i);
    } else if(2*m<2048) {
        for(int i=0;i<m;++i) fold(i);
    } else {
        vector<thread> pool;
        for(int j=0;j<workers;++j) pool.emplace_back([&,j]{
            for(int i=j*m/workers;i<(j+1)*m/workers;++i) fold(i);
        });
        for(auto& t:pool) t.join();
    }
}
