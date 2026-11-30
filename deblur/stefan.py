import resource
import time

def get_start():
    return resource.getrusage(resource.RUSAGE_CHILDREN), time.process_time()

def get_time(start):
    end_usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    end_process_time = time.process_time()
    child_cpu = (
        end_usage.ru_utime - start[0].ru_utime
        + end_usage.ru_stime - start[0].ru_stime
    ) + (end_process_time - start[1])
    return child_cpu
