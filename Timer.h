#include<chrono>

class Timer {
private:
    std::chrono::time_point<std::chrono::high_resolution_clock> start_wall;
    clock_t start_cpu;
    
public:
    Timer() {
        start_wall = std::chrono::high_resolution_clock::now();
        start_cpu = clock();
    }
    
    double getWallSeconds() {
        auto end = std::chrono::high_resolution_clock::now();
        auto duration = std::chrono::duration_cast<std::chrono::microseconds>(end - start_wall);
        return duration.count() / 1000000.0;
    }
    
    double getCPUSeconds() {
        clock_t end = clock();
        return (double)(end - start_cpu) / CLOCKS_PER_SEC;
    }
};