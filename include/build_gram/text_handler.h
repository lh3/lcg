//
// Created by Diaz, Diego on 17.9.2023.
//

#ifndef LCG_TEXT_HANDLER_H
#define LCG_TEXT_HANDLER_H

#include "plain_gram.h"
#include <unistd.h>
#include <sys/stat.h>
#include <cerrno>
#include <cstring>
#include <iostream>
#include <zlib.h>

enum text_format{
    UNKNOWN=0,
    PLAIN=1,
    FASTA=2,
    FASTA_GZ=3,//gzip'd Fasta: it is decompressed while reading, so the text chunks hold plain Fasta
    FASTQ=4
};

struct text_chunk {

    typedef uint32_t size_type;
    const plain_gram& sink_gram;
    plain_gram& gram;

    static constexpr uint8_t fmt_sep_symbols[5]={'\0', '\n', '>', '>', '@'};
    text_format format;//format of the input text

    size_t id{};//chunk id
    off_t n_bytes_before{};//number of bytes in the file before this chunk
    size_type sep_sym{};//symbol in the buffer delimiting consecutive strings
    size_type fmt_sep_sym{};//symbol in the text delimiting consecutive string entries

    off_t buffer_bytes{};
    off_t e_bytes{};

    uint8_t *text = nullptr;
    off_t text_bytes{}; //number of bytes the buffer can hold

    size_type * parse = nullptr;
    off_t parse_size=0;
    uint32_t round=0;

    //to measure time
    std::chrono::steady_clock::time_point t_start;
    std::chrono::steady_clock::time_point t_end;

    //area of the buffer free for satellite data
    off_t used_bytes=0;

    size_t empty_entries = 0;

    explicit text_chunk(const plain_gram& _sink_gram, plain_gram& ck_gram,
                        text_format& fmt): sink_gram(_sink_gram),
                                           gram(ck_gram),
                                           format(fmt),
                                           sep_sym(sink_gram.sep_sym()),
                                           fmt_sep_sym(fmt_sep_symbols[format]){
    }

    [[nodiscard]] off_t eff_buff_bytes() const{
        return e_bytes;
    }

    /*[[nodiscard]] size_t av_bytes() const{
        return buffer_bytes-used_bytes;
    }
    void add_used_bytes(off_t n_bytes){
        used_bytes+=n_bytes;
        assert(used_bytes<=buffer_bytes);
    }
    [[nodiscard]] std::pair<uint8_t*, size_t> get_free_mem_area() const {
        if(used_bytes==buffer_bytes){
            return {nullptr, 0};
        }else{
            return {text+used_bytes, av_bytes()};
        }

        for(auto & fps_set : fps){
            mem<uint64_t>::deallocate(fps_set);
        }
    }
    void update_used_bytes(off_t new_used_bytes){
        used_bytes = new_used_bytes;
    }*/

    void increase_capacity(off_t new_cap){
        if(new_cap>buffer_bytes){
            buffer_bytes = new_cap;
            if(text== nullptr){
                text = mem<uint8_t>::allocate(buffer_bytes);
            }else{
                text = mem<uint8_t>::reallocate(text, buffer_bytes);
            }
        }
    }

     uintptr_t dist(uint8_t* position) const {
        assert((uintptr_t) text<= (uintptr_t) position && (uintptr_t) position <= (uintptr_t) (text+buffer_bytes));
        return (uintptr_t) position - (uintptr_t) text;
    }

    [[nodiscard]] uintptr_t boundary() const {
        return (uintptr_t) (text+buffer_bytes);
    }

    ~text_chunk(){
        if(text!=nullptr){
            mem<uint8_t>::deallocate(text);
            text= nullptr;
        }
    }
};

void read_chunk_from_file(int fd, off_t& rem_text_bytes, off_t& read_text_bytes, text_chunk& chunk){

    off_t chunk_bytes = chunk.text_bytes<rem_text_bytes ? chunk.text_bytes : rem_text_bytes;
    chunk.text_bytes = chunk_bytes;

    off_t acc_bytes = 0;
    off_t read_bytes;
    const off_t fd_buff_bytes = 8388608;// 8MB buffer

    //chunk.text = (sym_type *) chunk.buffer;
    uint8_t * data = chunk.text;
    chunk.n_bytes_before = read_text_bytes;
    off_t i;

    while(true){

        while(chunk_bytes>0) {
            //fd_buff_bytes must stay as it is: if we lowered it to what is left of this round, it would
            //only get smaller each time the chunk grows, down to reads of a few bytes
            const off_t ask_bytes = fd_buff_bytes<chunk_bytes ? fd_buff_bytes : chunk_bytes;
            read_bytes = read(fd, data, ask_bytes);
            assert(read_bytes>0);

            data+=read_bytes;
            chunk_bytes-=read_bytes;
            acc_bytes+=read_bytes;
        }
        assert(chunk.text_bytes==acc_bytes);

        //we consumed all the file
        if(rem_text_bytes==chunk.text_bytes){
            chunk.e_bytes = chunk.text_bytes;
            rem_text_bytes = 0;
            read_text_bytes+=chunk.text_bytes;
            return;
        }

        //go to the leftmost separator symbol
        i = chunk.text_bytes-1;
        while(i>0 && chunk.text[i]!=chunk.fmt_sep_sym) i--;
        if(i>0) break;

        off_t tmp_ck_size = INT_CEIL(((chunk.text_bytes*125)/100), sizeof(text_chunk::size_type))*sizeof(text_chunk::size_type);
        tmp_ck_size = std::min(tmp_ck_size, rem_text_bytes);
        chunk_bytes = tmp_ck_size-chunk.text_bytes;
        chunk.text_bytes =  tmp_ck_size;

        chunk.increase_capacity(chunk.text_bytes);
        data = &chunk.text[chunk.text_bytes-chunk_bytes];
    }

    //move the pointer one position to the left so the next blocks contains the symbol indicating new entry.
    //It only applies to fastx files
    i-= chunk.format==FASTA || chunk.format==FASTQ;

    off_t eff_bytes = i+1;
    chunk.text_bytes = eff_bytes;
    chunk.e_bytes = eff_bytes;
    chunk.empty_entries = 0;

    off_t offset = acc_bytes-eff_bytes;
    rem_text_bytes-= eff_bytes;

    read_text_bytes = lseek(fd, -offset, SEEK_CUR);

}

// An input we cannot seek in: "-" (standard input), a pipe, a FIFO or a character device.
// Its size is unknown and it can be read only once.
inline bool is_stream_input(const std::string& i_file){
    if(i_file=="-") return true;
    struct stat st{};
    if(stat(i_file.c_str(), &st)!=0) return false;
    return S_ISFIFO(st.st_mode) || S_ISCHR(st.st_mode) || S_ISSOCK(st.st_mode);
}

// Bytes taken from a stream and not used yet. read_chunk_from_file() seeks back to the last separator
// of a chunk; a stream cannot do that, so the bytes after that separator are kept here and go first
// in the next chunk. If the stream is gzip'd, it is decompressed here.
struct stream_buffer{

    int fd=-1;

    //gzip'd input. We call inflate() ourselves instead of gzread(): gzread() does not reliably report an
    //input that ends in the middle of the compressed data, and a truncated file must not pass as a short one
    bool gzip=false;
    bool z_ready=false;//zs was initialized
    bool in_member=false;//we are inside a gzip member: its end has not been seen yet
    z_stream zs{};
    uint8_t *z_in=nullptr;//compressed bytes read from fd
    static constexpr size_t z_in_cap=1<<20;
    uint8_t *data=nullptr;
    off_t beg=0; //the pending bytes are data[beg..end)
    off_t end=0;
    off_t cap=0;
    bool eof=false;

    stream_buffer()=default;
    stream_buffer(const stream_buffer&)=delete;
    stream_buffer& operator=(const stream_buffer&)=delete;

    ~stream_buffer(){
        if(z_ready) inflateEnd(&zs);
        if(z_in!=nullptr) free(z_in);
        if(data!=nullptr) free(data);
    }

    void reset(int _fd, bool _gzip=false){
        fd = _fd;
        gzip = _gzip;
        beg = 0;
        end = 0;
        eof = false;

        if(gzip){
            if(z_in==nullptr) z_in = (uint8_t *)malloc(z_in_cap);
            //15+16: a 32 KiB window and a gzip header
            int ret = z_ready ? inflateReset(&zs) : inflateInit2(&zs, 15+16);
            if(z_in==nullptr || ret!=Z_OK){
                std::cerr<<"\nError: cannot set up the decompression of the gzip'd input"<<std::endl;
                exit(1);
            }
            z_ready = true;
            zs.next_in = z_in;
            zs.avail_in = 0;
            in_member = false;
        }
    }

    // read() that does not give up on a signal. It returns zero at the end of the input
    size_t read_fd(uint8_t *dst, size_t n) const {
        while(true){
            ssize_t r = read(fd, dst, n);
            if(r>=0) return (size_t)r;
            if(errno!=EINTR){
                std::cerr<<"\nError reading the input stream: "<<strerror(errno)<<std::endl;
                exit(1);
            }
        }
    }

    // Decompress up to n bytes to dst. It returns fewer than n bytes only when the input ends, and sets eof.
    // A gzip file may hold several members one after another (bgzip writes many): they are read as one text.
    off_t inflate_bytes(uint8_t *dst, off_t n){
        zs.next_out = dst;
        zs.avail_out = (uInt)n;
        while(zs.avail_out>0){
            if(zs.avail_in==0){
                zs.next_in = z_in;
                zs.avail_in = (uInt)read_fd(z_in, z_in_cap);
                if(zs.avail_in==0){
                    if(in_member){
                        std::cerr<<"\nError: the gzip'd input ends in the middle of the compressed data (a truncated file?)"<<std::endl;
                        exit(1);
                    }
                    eof = true;
                    break;
                }
            }

            if(!in_member){
                //between two members: zero padding may follow a member, then the next one starts
                while(zs.avail_in>0 && *zs.next_in==0){
                    zs.next_in++;
                    zs.avail_in--;
                }
                if(zs.avail_in==0) continue;
                inflateReset(&zs);
                in_member = true;
            }

            int ret = inflate(&zs, Z_NO_FLUSH);
            if(ret==Z_STREAM_END){
                in_member = false;
            }else if(ret!=Z_OK && ret!=Z_BUF_ERROR){
                std::cerr<<"\nError: the input is not valid gzip'd data ("<<(zs.msg!=nullptr ? zs.msg : "zlib error")<<")"<<std::endl;
                exit(1);
            }
        }
        return n-(off_t)zs.avail_out;
    }

    // Copy up to n bytes to dst: the pending bytes first, then new bytes from the input.
    // It returns fewer than n bytes only when the input ends.
    off_t read_bytes(uint8_t *dst, off_t n){
        off_t got = std::min(n, end-beg);
        if(got>0){
            memcpy(dst, data+beg, got);
            beg+=got;
            if(beg==end){
                beg = 0;
                end = 0;
            }
        }

        while(got<n && !eof){
            //a pipe returns what it has, usually less than we ask for
            off_t ask = std::min<off_t>(n-got, 1<<30);
            if(gzip){
                got+=inflate_bytes(dst+got, ask);
            }else{
                size_t r = read_fd(dst+got, ask);
                got+=(off_t)r;
                if(r==0) eof = true;
            }
        }
        return got;
    }

    // Put n bytes back, in front of the pending ones.
    void unread(const uint8_t *src, off_t n){
        if(n<=0) return;
        if(beg<n){
            off_t pending = end-beg;
            if(cap<n+pending){
                cap = n+pending;
                data = (uint8_t *)realloc(data, cap);
                if(data==nullptr){
                    std::cerr<<"\nError: not enough memory to buffer the input stream"<<std::endl;
                    exit(1);
                }
            }
            memmove(data+n, data+beg, pending);
            beg = n;
            end = n+pending;
        }
        beg-=n;
        memcpy(data+beg, src, n);
    }

    // True if the input has nothing else to give. Only reading tells, so this may take one byte ahead.
    bool exhausted(){
        if(end>beg) return false;
        if(!eof){
            uint8_t next;
            if(read_bytes(&next, 1)==1) unread(&next, 1);
        }
        return end==beg;
    }
};

// Same as read_chunk_from_file(), but for an input that cannot seek. It produces the same chunks:
// chunk.text_bytes bytes (more if they have no separator) cut at the last separator, or everything
// that is left if the input ends first. rem_text_bytes becomes zero when the input is exhausted.
inline void read_chunk_from_stream(stream_buffer& stream, off_t& rem_text_bytes, off_t& read_text_bytes, text_chunk& chunk){

    off_t chunk_bytes = chunk.text_bytes;
    off_t acc_bytes = 0;
    uint8_t * data = chunk.text;
    chunk.n_bytes_before = read_text_bytes;
    off_t i;

    while(true){

        off_t got = stream.read_bytes(data, chunk_bytes);
        acc_bytes+=got;

        //we consumed all the input
        if(got<chunk_bytes || stream.exhausted()){
            chunk.text_bytes = acc_bytes;
            chunk.e_bytes = acc_bytes;
            rem_text_bytes = 0;
            read_text_bytes+=acc_bytes;
            return;
        }
        assert(chunk.text_bytes==acc_bytes);

        //go to the leftmost separator symbol
        i = chunk.text_bytes-1;
        while(i>0 && chunk.text[i]!=chunk.fmt_sep_sym) i--;
        if(i>0) break;

        off_t tmp_ck_size = INT_CEIL(((chunk.text_bytes*125)/100), sizeof(text_chunk::size_type))*sizeof(text_chunk::size_type);
        chunk_bytes = tmp_ck_size-chunk.text_bytes;
        chunk.text_bytes =  tmp_ck_size;

        chunk.increase_capacity(chunk.text_bytes);
        data = &chunk.text[chunk.text_bytes-chunk_bytes];
    }

    //move the pointer one position to the left so the next blocks contains the symbol indicating new entry.
    //It only applies to fastx files
    i-= chunk.format==FASTA || chunk.format==FASTQ;

    off_t eff_bytes = i+1;
    chunk.text_bytes = eff_bytes;
    chunk.e_bytes = eff_bytes;
    chunk.empty_entries = 0;

    //what follows the last separator goes into the next chunk
    stream.unread(&chunk.text[eff_bytes], acc_bytes-eff_bytes);
    read_text_bytes+=eff_bytes;
}
#endif //LCG_TEXT_HANDLER_H
