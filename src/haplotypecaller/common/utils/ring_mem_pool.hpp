#ifndef _RING_MEM_POOL_H_
#define _RING_MEM_POOL_H_

#include <cstdlib>
#include <cstring>
#include <mutex>

#include "htslib/sam.h"

template <typename T>
class RingMemPool
{
public:
    RingMemPool()
        : memory_(nullptr)
        , tail_index_(0)
        , head_index_(0)
        , avail_(0)
        , blocks_(nullptr)
        , size_(0)
        , count_(0)
    {}

    ~RingMemPool() {}

    int init(size_t size, uint32_t count)
    {
        if (count == 0 || size == 0) {
            return 0;
        }

        size_t total_bytes = size * static_cast<size_t>(count);
        uint8_t* memory = new uint8_t[total_bytes];
        void** blocks = new void*[count];

        for (uint32_t i = 0; i < count; ++i) {
            blocks[i] = memory + static_cast<size_t>(i) * size;
        }

        memory_ = memory;
        blocks_ = blocks;
        size_ = size;
        count_ = count;
        tail_index_ = 0;
        head_index_ = 0;
        avail_ = count;
        return 1;
    }

    void term()
    {
        delete[] blocks_;
        blocks_ = nullptr;
        delete[] memory_;
        memory_ = nullptr;
        avail_ = 0;
        count_ = 0;
    }

    bool is_from_pool(const T* block) const
    {
        if (!block || !memory_ || count_ == 0) return false;
        const uint8_t* p = reinterpret_cast<const uint8_t*>(block);
        const uint8_t* end = memory_ + size_ * static_cast<size_t>(count_);
        return p >= memory_ && p < end;
    }

    T* alloc()
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (avail_ == 0) {
            return nullptr;  // Pool is full
        }

        T* ret = reinterpret_cast<T*>(blocks_[tail_index_]);
        blocks_[tail_index_] = nullptr;
        tail_index_ = (tail_index_ + 1 == count_) ? 0 : (tail_index_ + 1);
        --avail_;
        return ret;
    }

    void free(T* block)
    {
        if (!is_from_pool(block)) {
            return;
        }
        std::lock_guard<std::mutex> lock(mutex_);
        blocks_[head_index_] = reinterpret_cast<void*>(block);
        head_index_ = (head_index_ + 1 == count_) ? 0 : (head_index_ + 1);
        ++avail_;
    }

private:
    std::mutex mutex_;
    uint8_t* memory_;
    uint32_t tail_index_;
    uint32_t head_index_;
    uint32_t avail_;
    void** blocks_;
    size_t size_;
    uint32_t count_;
};

/*******************************************************************************
 * @brief 特化bam1_t*
 *
 * @tparam
 * *****************************************************************************
 */

static const uint32_t BAM_DATA_SIZE = 2048;
static const uint32_t BAM_DATA_CAPACITY = sizeof(bam1_t) + BAM_DATA_SIZE;

template <>
inline bam1_t* RingMemPool<bam1_t>::alloc()
{
    std::lock_guard<std::mutex> lock(mutex_);
    if (avail_ == 0) {
        return nullptr;  // Pool is full
    }

    void* res = blocks_[tail_index_];
    blocks_[tail_index_] = nullptr;
    tail_index_ = (tail_index_ + 1 == count_) ? 0 : (tail_index_ + 1);
    --avail_;

    bam1_t* ret = reinterpret_cast<bam1_t*>(res);
    ret->data = reinterpret_cast<uint8_t*>((uint8_t*)res + sizeof(bam1_t));
    ret->m_data = BAM_DATA_SIZE;
    ret->mempolicy = BAM_USER_OWNS_DATA | BAM_USER_OWNS_STRUCT;
    return ret;
}

#endif  // _RING_MEM_POOL_H_
