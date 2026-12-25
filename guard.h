#pragma once
#include <cstdlib>
#include <cstdio>
#include <ctime>
#include <chrono>
#include <algorithm>
#include <sys/resource.h>
#include <sys/statvfs.h>
#include <unistd.h>
// Optional pacing, no change of scheduling priority.
inline void guard(){
    static auto start=time(nullptr);
    static const char *stop=std::getenv("DELAY_STOP_FILE");
    static const char *pace=std::getenv("DELAY_DUTY");
    static double duty=pace?std::atof(pace):1;
    static auto prev=std::clock();
    if(duty>0 && duty<1){
        double dt=double(std::clock()-prev)/CLOCKS_PER_SEC;
        if(dt>.003){
            usleep((unsigned)std::min(800000.,1.e6*dt*(1/duty-1)));
            prev=std::clock();
        }
    }
    struct statvfs st;
    struct rusage ru;
#ifdef __APPLE__
    constexpr long rss_limit=380000000;
#else
    constexpr long rss_limit=370000;
#endif
    auto check=[](bool ok,const char* reason){
        if(!ok){
            std::fprintf(stderr,"Stopped by resource guard (%s)\n",reason);
            std::exit(75);
        }
    };
    check(!stop || access(stop,F_OK)!=0,"stop file");
    check(statvfs(".",&st)==0 && double(st.f_bavail)*st.f_frsize>=4.85e9,"disk space");
    check(getrusage(RUSAGE_SELF,&ru)==0 && ru.ru_maxrss<=rss_limit,"memory");
    check(time(nullptr)-start<=1100,"run time");
}
