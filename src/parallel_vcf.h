#ifndef PARALLEL_VCF_H
#define PARALLEL_VCF_H

#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

#include <htslib/bgzf.h>
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>
#include <htslib/thread_pool.h>
#include <htslib/vcf.h>

// Worker threads shared by VCF decompression, parsing, formatting and compression, so that together with the calling thread
// they never exceed n_threads.
class vcf_workers_t {
public:
    explicit vcf_workers_t(int n_threads) : n_threads(n_threads) {
        if (n_threads <= 1) return;
        pool.pool = hts_tpool_init(n_threads-1);
        if (pool.pool == NULL) throw std::runtime_error("Failed to create the VCF thread pool.");
    }
    ~vcf_workers_t() { if (pool.pool) hts_tpool_destroy(pool.pool); }
    vcf_workers_t(const vcf_workers_t&) = delete;
    vcf_workers_t& operator=(const vcf_workers_t&) = delete;

    void attach(htsFile* file, const std::string& fname) {
        if (pool.pool && hts_set_opt(file, HTS_OPT_THREAD_POOL, &pool) != 0) throw std::runtime_error("Failed to attach the VCF thread pool to " + fname + ".");
    }

    // produce returns the next task, or null when there are no more. work runs on the workers. consume receives the tasks in the
    // order they were produced. produce and consume run on the calling thread.
    template<class T> void run_in_order(const std::function<std::unique_ptr<T>()>& produce, const std::function<void(T&)>& work, const std::function<void(T&)>& consume) {
        if (!pool.pool) {
            while (std::unique_ptr<T> task = produce()) {
                work(*task);
                consume(*task);
            }
            return;
        }

        const int max_pending = 4*n_threads;
        std::unique_ptr<hts_tpool_process, decltype(&hts_tpool_process_destroy)> queue(hts_tpool_process_init(pool.pool, max_pending, 0), &hts_tpool_process_destroy);
        if (!queue) throw std::runtime_error("Failed to create a VCF task queue.");
        int pending = 0;
        std::exception_ptr error;
        auto consume_next = [&]() {
            hts_tpool_result* result = hts_tpool_next_result_wait(queue.get());
            if (result == NULL) throw std::runtime_error("The VCF task queue was shut down.");
            std::unique_ptr<job_t<T>> job((job_t<T>*) hts_tpool_result_data(result));
            hts_tpool_delete_result(result, 0);
            pending--;
            if (error) return;
            try {
                if (job->error) std::rethrow_exception(job->error);
                consume(*job->task);
            } catch (...) {
                error = std::current_exception();
            }
        };
        while (!error) {
            std::unique_ptr<job_t<T>> job(new job_t<T>());
            try {
                job->task = produce();
            } catch (...) {
                error = std::current_exception();
            }
            if (!job->task) break;
            job->work = &work;
            if (pending == max_pending) consume_next();
            if (hts_tpool_dispatch(pool.pool, queue.get(), run_job<T>, job.get()) != 0) {
                error = std::make_exception_ptr(std::runtime_error("Failed to queue a VCF task."));
                break;
            }
            job.release();
            pending++;
        }
        while (pending > 0) consume_next();
        if (error) std::rethrow_exception(error);
    }

    // Calls work(begin, end) for consecutive blocks of [0, size).
    void run_blocks(size_t size, size_t block_size, const std::function<void(size_t, size_t)>& work) {
        size_t next = 0;
        run_in_order<size_t>(
            [&]() {
                std::unique_ptr<size_t> begin;
                if (next < size) begin.reset(new size_t(next));
                next += block_size;
                return begin;
            },
            [&](size_t& begin) { work(begin, std::min(size, begin+block_size)); },
            [](size_t&) {});
    }

    const int n_threads;

private:
    template<class T> struct job_t {
        std::unique_ptr<T> task;
        const std::function<void(T&)>* work = nullptr;
        std::exception_ptr error;
    };

    template<class T> static void* run_job(void* arg) {
        job_t<T>* job = (job_t<T>*) arg;
        try {
            (*job->work)(*job->task);
        } catch (...) {
            job->error = std::current_exception();
        }
        return job;
    }

    htsThreadPool pool = {NULL, 0};
};

struct vcf_kstring_t : kstring_t {
    vcf_kstring_t() { l = m = 0; s = NULL; }
    ~vcf_kstring_t() { free(s); }
    vcf_kstring_t(const vcf_kstring_t&) = delete;
    vcf_kstring_t& operator=(const vcf_kstring_t&) = delete;
};

typedef std::unique_ptr<bcf_hdr_t, decltype(&bcf_hdr_destroy)> vcf_hdr_ptr_t;
typedef std::unique_ptr<bcf1_t, decltype(&bcf_destroy)> vcf_record_ptr_t;

// Reads a VCF, parsing its records on the workers.
class vcf_reader_t {
public:
    vcf_reader_t(const std::string& fname, vcf_workers_t& workers) : hdr(NULL, &bcf_hdr_destroy), fname(fname), workers(workers), file(bcf_open(fname.c_str(), "r"), &hts_close), clean_hdr(NULL, &bcf_hdr_destroy) {
        if (!file) throw std::runtime_error("Unable to open file " + fname + ".");
        workers.attach(file.get(), fname);
        hdr.reset(bcf_hdr_read(file.get()));
        if (!hdr) throw std::runtime_error("Unable to read VCF header from " + fname + ".");
        clean_hdr.reset(bcf_hdr_dup(hdr.get()));
        if (!clean_hdr) throw std::runtime_error("Unable to copy the VCF header of " + fname + ".");
    }

    // Calls convert(header, record, record_idx, result) for every record on the workers, with one result per batch of consecutive
    // records, and consume(result) in file order on the calling thread. record_idx is the position of the record in the file.
    // The record is reused after convert returns.
    template<class T> void read_indexed(const std::function<void(bcf_hdr_t*, bcf1_t*, size_t, T&)>& convert, const std::function<void(T&)>& consume) {
        const bool is_bcf = file->format.format == bcf;
        workers.run_in_order<batch_t<T>>(
            [&]() { return is_bcf ? next_bcf_batch<T>() : next_vcf_batch<T>(); },
            [&](batch_t<T>& batch) {
                vcf_hdr_ptr_t worker_hdr = take_hdr();
                if (convert_batch(worker_hdr.get(), batch, convert)) return_hdr(std::move(worker_hdr));
            },
            [&](batch_t<T>& batch) {
                if (batch.undeclared) {
                    // Parsing adds undeclared contigs and tags to the header, so these batches must use the caller's header.
                    batch.result.reset(new T());
                    convert_batch(hdr.get(), batch, convert);
                }
                consume(*batch.result);
            });
    }

    template<class T> void read(const std::function<void(bcf_hdr_t*, bcf1_t*, T&)>& convert, const std::function<void(T&)>& consume) {
        read_indexed<T>([&](bcf_hdr_t* record_hdr, bcf1_t* record, size_t, T& result) { convert(record_hdr, record, result); }, consume);
    }

    vcf_hdr_ptr_t hdr;

private:
    template<class T> struct batch_t {
        std::string text;
        std::vector<size_t> line_ends;
        std::vector<vcf_record_ptr_t> records;
        size_t first_record_idx = 0;
        std::unique_ptr<T> result{new T()};
        bool undeclared = false;
    };

    template<class T> std::unique_ptr<batch_t<T>> next_vcf_batch() {
        const size_t max_batch_bytes = 1<<18;
        std::unique_ptr<batch_t<T>> batch(new batch_t<T>());
        batch->text.reserve(max_batch_bytes+(1<<14));
        while (batch->text.size() < max_batch_bytes) {
            int status = hts_getline(file.get(), '\n', &line);
            if (status == -1) break;
            if (status < -1) throw std::runtime_error("Failed to read records from " + fname + ".");
            batch->text.append(line.s, line.l);
            batch->line_ends.push_back(batch->text.size());
        }
        batch->first_record_idx = n_records;
        n_records += batch->line_ends.size();
        if (batch->line_ends.empty()) batch.reset();
        return batch;
    }

    template<class T> std::unique_ptr<batch_t<T>> next_bcf_batch() {
        const size_t max_batch_records = 256;
        std::unique_ptr<batch_t<T>> batch(new batch_t<T>());
        while (batch->records.size() < max_batch_records) {
            vcf_record_ptr_t record(bcf_init(), &bcf_destroy);
            int status = bcf_read(file.get(), hdr.get(), record.get());
            if (status == -1) break;
            if (status < -1) throw std::runtime_error("Failed to read records from " + fname + ".");
            batch->records.push_back(std::move(record));
        }
        batch->first_record_idx = n_records;
        n_records += batch->records.size();
        if (batch->records.empty()) batch.reset();
        return batch;
    }

    // Returns false if a worker's header no longer matches the file header.
    template<class T> bool convert_batch(bcf_hdr_t* batch_hdr, batch_t<T>& batch, const std::function<void(bcf_hdr_t*, bcf1_t*, size_t, T&)>& convert) {
        size_t record_idx = batch.first_record_idx;
        for (vcf_record_ptr_t& record : batch.records) convert(batch_hdr, record.get(), record_idx++, *batch.result);
        vcf_record_ptr_t record(bcf_init(), &bcf_destroy);
        vcf_kstring_t text; // parsing modifies the line
        size_t begin = 0;
        for (size_t end : batch.line_ends) {
            text.l = 0;
            if (kputsn(batch.text.data()+begin, end-begin, &text) < 0) throw std::bad_alloc();
            if (vcf_parse(&text, batch_hdr, record.get()) < 0) throw std::runtime_error("Failed to parse a record of " + fname + ".");
            if (batch_hdr != hdr.get() && (record->errcode & (BCF_ERR_CTG_UNDEF|BCF_ERR_TAG_UNDEF))) {
                batch.undeclared = true;
                return false;
            }
            convert(batch_hdr, record.get(), record_idx++, *batch.result);
            begin = end;
        }
        return true;
    }

    vcf_hdr_ptr_t take_hdr() {
        {
            std::lock_guard<std::mutex> lock(mtx);
            if (!free_hdrs.empty()) {
                vcf_hdr_ptr_t free_hdr = std::move(free_hdrs.back());
                free_hdrs.pop_back();
                return free_hdr;
            }
        }
        vcf_hdr_ptr_t new_hdr(bcf_hdr_dup(clean_hdr.get()), &bcf_hdr_destroy);
        if (!new_hdr) throw std::runtime_error("Unable to copy the VCF header of " + fname + ".");
        return new_hdr;
    }

    void return_hdr(vcf_hdr_ptr_t used_hdr) {
        std::lock_guard<std::mutex> lock(mtx);
        free_hdrs.push_back(std::move(used_hdr));
    }

    std::string fname;
    vcf_workers_t& workers;
    std::unique_ptr<htsFile, decltype(&hts_close)> file;
    vcf_hdr_ptr_t clean_hdr;
    std::vector<vcf_hdr_ptr_t> free_hdrs;
    std::mutex mtx;
    vcf_kstring_t line;
    size_t n_records = 0;
};

// Consecutive VCF lines produced by a worker.
class vcf_lines_t {
public:
    struct line_t {
        int32_t rid;
        hts_pos_t pos;
        size_t begin, len;
    };

    void add(const bcf_hdr_t* hdr, bcf1_t* record) {
        size_t begin = text.l;
        if (vcf_format(hdr, record, &text) != 0) throw std::runtime_error("Failed to format a VCF record.");
        lines.push_back({record->rid, record->pos, begin, text.l-begin});
    }

    const char* data(const line_t& line) const { return text.s+line.begin; }

    std::vector<line_t> lines;

private:
    vcf_kstring_t text;
};

// Writes a compressed VCF. Records can be formatted by the workers and written as text.
class vcf_writer_t {
public:
    vcf_writer_t(const std::string& fname, bcf_hdr_t* hdr, vcf_workers_t& workers) : fname(fname), hdr(hdr), workers(workers), file(bcf_open(fname.c_str(), "wz"), &hts_close) {
        if (!file) throw std::runtime_error("Unable to open file " + fname + ".");
        workers.attach(file.get(), fname);
        if (bcf_hdr_write(file.get(), hdr) != 0) throw std::runtime_error("Failed to write VCF header to " + fname + ".");
    }

    void write(const char* line, size_t len) {
        BGZF* bgzf = file->fp.bgzf;
        if (bgzf_flush_try(bgzf, len) < 0 || bgzf_write(bgzf, line, len) != ssize_t(len)) throw std::runtime_error("Failed to write VCF record to " + fname + ".");
    }

    void write(const vcf_lines_t& records) {
        for (const auto& line : records.lines) write(records.data(line), line.len);
    }

    // Writes size records in order. format(i, lines) runs on the workers and adds record i to lines.
    void write_all(size_t size, const std::function<void(size_t, vcf_lines_t&)>& format) {
        const size_t block_size = 256;
        struct block_t {
            size_t begin, end;
            vcf_lines_t lines;
        };
        size_t next = 0;
        workers.run_in_order<block_t>(
            [&]() {
                std::unique_ptr<block_t> block;
                if (next < size) {
                    block.reset(new block_t());
                    block->begin = next;
                    block->end = next = std::min(next+block_size, size);
                }
                return block;
            },
            [&](block_t& block) {
                for (size_t i = block.begin; i < block.end; i++) format(i, block.lines);
            },
            [&](block_t& block) { write(block.lines); });
    }

    // Writes the lines sorted by position. Lines at the same position keep their order.
    void write_sorted(const std::vector<std::unique_ptr<vcf_lines_t>>& batches) {
        struct sort_entry_t {
            int32_t rid;
            hts_pos_t pos;
            const char* line;
            size_t len;
        };
        std::vector<sort_entry_t> entries;
        for (const auto& batch : batches) {
            for (const auto& line : batch->lines) entries.push_back({line.rid, line.pos, batch->data(line), line.len});
        }
        std::stable_sort(entries.begin(), entries.end(), [](const sort_entry_t& a, const sort_entry_t& b) { return std::tie(a.rid, a.pos) < std::tie(b.rid, b.pos); });
        for (const auto& entry : entries) write(entry.line, entry.len);
    }

    void close() {
        if (hts_close(file.release()) != 0) throw std::runtime_error("Failed to finalize " + fname + ".");
    }

    void close_and_index() {
        close();
        if (tbx_index_build3(fname.c_str(), NULL, 0, workers.n_threads-1, &tbx_conf_vcf) != 0) throw std::runtime_error("Failed to index " + fname + ".");
    }

private:
    std::string fname;
    bcf_hdr_t* hdr;
    vcf_workers_t& workers;
    std::unique_ptr<htsFile, decltype(&hts_close)> file;
};

#endif // PARALLEL_VCF_H
