#ifndef NIS_UNCERTAINTY_PARALLEL_HPP
#define NIS_UNCERTAINTY_PARALLEL_HPP

#include <algorithm>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

// The threads of the linear and the Monte Carlo methods. Not part of the public API.

namespace nis {
    namespace uncertainty {
        namespace detail {

            // 0 is all the cores
            inline int number_of_threads(int requested){
                if(requested > 0){
                    return requested;
                }
                return std::max(1, static_cast<int>(std::thread::hardware_concurrency()));
            }

            // Runs work(first, last) for the parts [first, last) of [0, size), each at most chunk long, on at most
            // `threads` threads. Each part is done one time, by one thread. The first error stops the other parts
            // and is thrown again here.
            template<typename F>
            void parallel_for(int size, int threads, int chunk, const F& work){
                if(size <= 0){
                    return;
                }
                chunk = std::max(1, chunk);
                const int parts = (size + chunk - 1)/chunk;
                std::mutex mutex;
                int next = 0;
                std::exception_ptr error;
                const auto worker = [&](){
                    while(true){
                        int part;
                        {
                            std::lock_guard<std::mutex> lock(mutex);
                            if((next >= parts) || error){
                                return;
                            }
                            part = next++;
                        }
                        try{
                            work(part*chunk, std::min(size, (part + 1)*chunk));
                        }
                        catch(...){
                            std::lock_guard<std::mutex> lock(mutex);
                            if(!error){
                                error = std::current_exception();
                            }
                        }
                    }
                };
                const int count = std::max(1, std::min(threads, parts));
                if(count == 1){
                    worker();
                }
                else{
                    std::vector<std::thread> pool;
                    pool.reserve(count);
                    for(int t = 0; t < count; ++t){
                        pool.emplace_back(worker);
                    }
                    for(auto& thread: pool){
                        thread.join();
                    }
                }
                if(error){
                    std::rethrow_exception(error);
                }
            }
        }
    }
}

#endif // NIS_UNCERTAINTY_PARALLEL_HPP
