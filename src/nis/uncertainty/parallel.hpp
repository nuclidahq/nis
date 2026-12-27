#ifndef NIS_UNCERTAINTY_PARALLEL_HPP
#define NIS_UNCERTAINTY_PARALLEL_HPP

#include <algorithm>
#include <condition_variable>
#include <exception>
#include <functional>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <vector>

#ifdef __linux__
#include <fstream>
#include <sched.h>
#include <string>
#endif

// The threads of the linear and the Monte Carlo methods. Not part of the public API.

namespace nis {
    namespace uncertainty {
        namespace detail {

#ifdef __linux__
            // the CPUs of the quota of one cgroup directory, 0 for no quota: cpu.max (cgroup v2), or
            // cpu.cfs_quota_us and cpu.cfs_period_us (v1)
            inline int cgroup_quota_cpus(const std::string& directory, bool v2){
                long long quota = -1;
                long long period = 0;
                std::string text;
                if(v2){
                    std::ifstream max(directory + "/cpu.max");
                    if(!(max >> text >> period)){
                        return 0;
                    }
                    if(text == "max"){
                        return 0;
                    }
                    try{
                        quota = std::stoll(text);
                    }
                    catch(const std::exception&){
                        return 0;
                    }
                }
                else{
                    std::ifstream v1_quota(directory + "/cpu.cfs_quota_us");
                    std::ifstream v1_period(directory + "/cpu.cfs_period_us");
                    if(!(v1_quota >> quota) || !(v1_period >> period)){
                        return 0;
                    }
                }
                if((quota <= 0) || (period <= 0)){
                    return 0;
                }
                return static_cast<int>(std::max(1LL, (quota + period - 1)/period));
            }

            // the CPUs of the smallest cgroup quota of this process (i.e. docker --cpus 2, or CPUQuota of a systemd
            // service), 0 for no quota. The cgroup of the process (/proc/self/cgroup) and its parents, as a quota of
            // a parent also limits the process. In a container the path is "/", so that is the root.
            inline int cgroup_cpus(){
                std::string v2_path, v1_path;
                std::ifstream self("/proc/self/cgroup");
                std::string line;
                while(std::getline(self, line)){
                    // hierarchy-ID:controllers:path
                    const auto first = line.find(':');
                    const auto second = (first == std::string::npos) ? first : line.find(':', first + 1);
                    if(second == std::string::npos){
                        continue;
                    }
                    const std::string controllers = line.substr(first + 1, second - first - 1);
                    const std::string path = line.substr(second + 1);
                    if(line.compare(0, first, "0") == 0 && controllers.empty()){
                        v2_path = path;
                    }
                    else if(("," + controllers + ",").find(",cpu,") != std::string::npos){
                        v1_path = path;
                    }
                }
                int cpus = 0;
                const auto take = [&](int quota){
                    if(quota > 0){
                        cpus = (cpus > 0) ? std::min(cpus, quota) : quota;
                    }
                };
                // from the cgroup of the process to the root
                const auto walk = [&](std::string path, bool v2){
                    while(true){
                        while((path.size() > 1) && (path.back() == '/')){
                            path.pop_back();
                        }
                        const std::string sub = (path == "/") ? "" : path;
                        take(cgroup_quota_cpus((v2 ? "/sys/fs/cgroup" : "/sys/fs/cgroup/cpu") + sub, v2));
                        if(path.empty() || (path == "/")){
                            break;
                        }
                        const auto slash = path.rfind('/');
                        path = (slash == std::string::npos || slash == 0) ? "/" : path.substr(0, slash);
                    }
                };
                walk(v2_path.empty() ? "/" : v2_path, true);
                walk(v1_path.empty() ? "/" : v1_path, false);
                return cpus;
            }
#endif

            // The cores that this process can use: std::thread::hardware_concurrency gives the cores of the machine,
            // so on Linux also the CPU affinity (i.e. taskset, a cpuset) and a cgroup quota (i.e. a container).
            inline int available_cores(){
                int cores = static_cast<int>(std::thread::hardware_concurrency());
#ifdef __linux__
                cpu_set_t set;
                CPU_ZERO(&set);
                if(sched_getaffinity(0, sizeof(set), &set) == 0){
                    const int affinity = CPU_COUNT(&set);
                    if(affinity > 0){
                        cores = (cores > 0) ? std::min(cores, affinity) : affinity;
                    }
                }
                const int quota = cgroup_cpus();
                if(quota > 0){
                    cores = (cores > 0) ? std::min(cores, quota) : quota;
                }
#endif
                return std::max(1, cores);
            }

            // 0 is all the cores. More threads than cores do not make the work faster, so that is the limit.
            inline int number_of_threads(int requested){
                const int cores = available_cores();
                return (requested > 0) ? std::min(requested, cores) : cores;
            }

            // Threads that are made one time and then do many parallel loops, i.e. one loop for each CRAM pole of
            // the linear method. The thread that calls run() is worker 0 and also does parts of the work.
            class ThreadPool{
                public:
                    explicit ThreadPool(int threads){
                        const int count = std::max(1, threads);
                        workers_.reserve(count - 1);
                        try{
                            for(int t = 1; t < count; ++t){
                                workers_.emplace_back([this, t](){ _loop(t); });
                            }
                        }
                        catch(...){
                            // stop and join the threads that were made, else their destructors call std::terminate
                            _stop();
                            throw;
                        }
                    }

                    ~ThreadPool(){
                        _stop();
                    }

                    ThreadPool(const ThreadPool&) = delete;
                    ThreadPool& operator=(const ThreadPool&) = delete;

                    // the number of workers, with the thread that calls run()
                    int size() const{
                        return static_cast<int>(workers_.size()) + 1;
                    }

                    // Runs work(worker, first, last) for the parts [first, last) of [0, size), each at most chunk
                    // long. worker is from 0 to size() - 1, and one worker does one part at a time, so it can use
                    // its own buffers. Each part is done one time. The first error stops the other parts and is
                    // thrown again here. Only one loop at a time: a call while a loop runs (from another thread, or
                    // from work) throws std::logic_error.
                    template<typename F>
                    void run(int size, int chunk, const F& work){
                        if(size <= 0){
                            return;
                        }
                        chunk = std::max(1, chunk);
                        const int parts = (size + chunk - 1)/chunk;
                        const Job job = [&](int worker, int part){
                            work(worker, part*chunk, std::min(size, (part + 1)*chunk));
                        };
                        {
                            std::lock_guard<std::mutex> lock(mutex_);
                            if(running_){
                                throw std::logic_error("ThreadPool::run is called while a loop runs");
                            }
                            running_ = true;
                            job_ = &job;
                            parts_ = parts;
                            next_ = 0;
                            error_ = nullptr;
                            busy_ = static_cast<int>(workers_.size());
                            ++generation_;
                        }
                        start_.notify_all();
                        _work(0);
                        std::exception_ptr error;
                        {
                            std::unique_lock<std::mutex> lock(mutex_);
                            done_.wait(lock, [this](){ return busy_ == 0; });
                            job_ = nullptr;
                            running_ = false;
                            error = error_;
                            error_ = nullptr;
                        }
                        if(error){
                            std::rethrow_exception(error);
                        }
                    }

                private:
                    using Job = std::function<void(int, int)>;

                    void _work(int worker){
                        while(true){
                            int part;
                            const Job* job;
                            {
                                std::lock_guard<std::mutex> lock(mutex_);
                                if((next_ >= parts_) || error_){
                                    return;
                                }
                                part = next_++;
                                job = job_;
                            }
                            try{
                                (*job)(worker, part);
                            }
                            catch(...){
                                std::lock_guard<std::mutex> lock(mutex_);
                                if(!error_){
                                    error_ = std::current_exception();
                                }
                            }
                        }
                    }

                    void _loop(int worker){
                        unsigned long long seen = 0;
                        while(true){
                            {
                                std::unique_lock<std::mutex> lock(mutex_);
                                start_.wait(lock, [&](){ return stop_ || (generation_ != seen); });
                                if(stop_){
                                    return;
                                }
                                seen = generation_;
                            }
                            _work(worker);
                            {
                                std::lock_guard<std::mutex> lock(mutex_);
                                if(--busy_ == 0){
                                    done_.notify_one();
                                }
                            }
                        }
                    }

                    void _stop(){
                        {
                            std::lock_guard<std::mutex> lock(mutex_);
                            stop_ = true;
                        }
                        start_.notify_all();
                        for(auto& worker: workers_){
                            if(worker.joinable()){
                                worker.join();
                            }
                        }
                    }

                    std::mutex mutex_;
                    std::condition_variable start_;
                    std::condition_variable done_;
                    const Job* job_ = nullptr;
                    int parts_ = 0;
                    int next_ = 0;
                    int busy_ = 0;
                    unsigned long long generation_ = 0;
                    bool stop_ = false;
                    bool running_ = false;
                    std::exception_ptr error_;
                    std::vector<std::thread> workers_;
            };

            // One parallel loop: work(first, last) for the parts [first, last) of [0, size), each at most chunk
            // long, on at most `threads` threads. The first error stops the other parts and is thrown again here.
            template<typename F>
            void parallel_for(int size, int threads, int chunk, const F& work){
                if(size <= 0){
                    return;
                }
                chunk = std::max(1, chunk);
                const int parts = (size + chunk - 1)/chunk;
                ThreadPool pool(std::min(threads, parts));
                pool.run(size, chunk, [&](int, int first, int last){ work(first, last); });
            }
        }
    }
}

#endif // NIS_UNCERTAINTY_PARALLEL_HPP
