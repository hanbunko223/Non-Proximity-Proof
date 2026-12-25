#pragma once
static double cpu() {
    rusage ru;
    need(getrusage(RUSAGE_SELF,&ru)==0,"CPU time");
    auto secs=[](timeval t) {return t.tv_sec+1e-6*t.tv_usec;};
    return secs(ru.ru_utime)+secs(ru.ru_stime);
}
static void report(const Argument& a, double cpu_s) {
    cout<<",\"cpu_s\":"<<cpu_s<<",\"ledger\":{";
    bool first=true;
    size_t length=0;
    for (auto& [tag,count]:a.ledger) {
        if(!first) cout<<",";
        cout<<"\""<<tag<<"\":"<<count;
        first=false;
        length+=count;
    }
    need(length==a.bytes.size() && length==a.pos,"wire accounting");
    cout<<"}";
}
