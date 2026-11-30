#ifndef PAIRHMM_CONTEXT_H_
#define PAIRHMM_CONTEXT_H_

#include <algorithm>
#include <cmath>
#include <mutex>

namespace pairhmm {
namespace common {

#define MAX_QUAL                    254
#define MAX_JACOBIAN_TOLERANCE      8.0
#define JACOBIAN_LOG_TABLE_STEP     0.0001
#define JACOBIAN_LOG_TABLE_INV_STEP (1.0 / JACOBIAN_LOG_TABLE_STEP)
#define JACOBIAN_LOG_TABLE_SIZE     ((int)(MAX_JACOBIAN_TOLERANCE / JACOBIAN_LOG_TABLE_STEP) + 1)

/**
 * @brief 概率计算上下文基类
 * 
 * 提供查找表和雅可比对数计算
 */
template <class NUMBER>
class ContextBase {
public:
    static NUMBER ph2pr[128];  // Phred 质量分数到概率的转换表
    static NUMBER INITIAL_CONSTANT;
    static NUMBER LOG10_INITIAL_CONSTANT;
    static NUMBER RESULT_THRESHOLD;
    
    static bool staticMembersInitializedFlag;
    static NUMBER jacobianLogTable[JACOBIAN_LOG_TABLE_SIZE];
    static NUMBER matchToMatchProb[((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1];
    
    static void initializeStaticMembers() {
        initializeJacobianLogTable();
        initializeMatchToMatchProb();
    }
    
    static void deleteStaticMembers() {
        if (staticMembersInitializedFlag) {
            staticMembersInitializedFlag = false;
        }
    }
    
    static void initializeJacobianLogTable() {
        for (int k = 0; k < JACOBIAN_LOG_TABLE_SIZE; k++) {
            jacobianLogTable[k] = (NUMBER)(log10(1.0 + pow(10.0, -((double)k) * JACOBIAN_LOG_TABLE_STEP)));
        }
    }
    
    static void initializeMatchToMatchProb() {
        double LN10 = log(10);
        double INV_LN10 = 1.0 / LN10;
        for (int i = 0, offset = 0; i <= MAX_QUAL; offset += ++i) {
            for (int j = 0; j <= i; j++) {
                double log10Sum = approximateLog10SumLog10(-0.1 * i, -0.1 * j);
                double matchToMatchLog10 = log1p(-std::min(1.0, pow(10, log10Sum))) * INV_LN10;
                matchToMatchProb[offset + j] = (NUMBER)(pow(10, matchToMatchLog10));
            }
        }
    }
    
    static int fastRound(NUMBER d) {
        return (d > ((NUMBER)0.0)) ? (int)(d + ((NUMBER)0.5)) : (int)(d - ((NUMBER)0.5));
    }
    
    static NUMBER approximateLog10SumLog10(NUMBER small, NUMBER big) {
        // 确保 small 是较小值
        if (small > big) {
            NUMBER t = big;
            big = small;
            small = t;
        }
        
        if (std::isinf(small) == 1 || std::isinf(big) == 1) return big;
        
        NUMBER diff = big - small;
        if (diff >= ((NUMBER)MAX_JACOBIAN_TOLERANCE)) return big;
        
        // 使用雅可比对数恒等式: log10(10^x + 10^y) = max(x,y) + log10(1+10^-|x-y|)
        int ind = fastRound((NUMBER)(diff * ((NUMBER)JACOBIAN_LOG_TABLE_INV_STEP)));
        return big + jacobianLogTable[ind];
    }
};

// 通用模板（未特化）
template <class NUMBER>
class Context : public ContextBase<NUMBER> {};

// double 特化
template <>
class Context<double> : public ContextBase<double> {
public:
    Context() : ContextBase<double>() {
        static std::once_flag init_once;
        std::call_once(init_once, []() {
            initializeStaticMembers();
            
            for (int x = 0; x < 128; x++) {
                ph2pr[x] = pow(10.0, -((double)x) / 10.0);
            }
            
            INITIAL_CONSTANT = ldexp(1.0, 1020.0);
            LOG10_INITIAL_CONSTANT = log10(INITIAL_CONSTANT);
            RESULT_THRESHOLD = 0.0;
            
            staticMembersInitializedFlag = true;
        });
    }
    
    double LOG10(double v) { return log10(v); }
    inline double POW(double b, double e) { return pow(b, e); }
    
    static double _(double n) { return n; }
    static double _(float n) { return ((double)n); }
    
    inline double set_mm_prob(uint8_t insQual, uint8_t delQual) {
        uint8_t minQual = delQual;
        uint8_t maxQual = insQual;
        if (insQual <= delQual) {
            minQual = insQual;
            maxQual = delQual;
        }
        
        return MAX_QUAL < maxQual 
            ? 1.0 - POW(10.0, approximateLog10SumLog10(-0.1 * minQual, -0.1 * maxQual))
            : matchToMatchProb[((maxQual * (maxQual + 1)) >> 1) + minQual];
    }
};

// float 特化
template <>
class Context<float> : public ContextBase<float> {
public:
    Context() : ContextBase<float>() {
        static std::once_flag init_once;
        std::call_once(init_once, []() {
            initializeStaticMembers();
            
            for (int x = 0; x < 128; x++) {
                ph2pr[x] = powf(10.f, -((float)x) / 10.f);
            }
            
            INITIAL_CONSTANT = ldexpf(1.f, 120.f);
            LOG10_INITIAL_CONSTANT = log10f(INITIAL_CONSTANT);
            RESULT_THRESHOLD = ldexpf(1.f, -110.f);
            
            staticMembersInitializedFlag = true;
        });
    }
    
    float LOG10(float v) { return log10f(v); }
    inline float POW(float b, float e) { return powf(b, e); }
    
    static float _(double n) { return ((float)n); }
    static float _(float n) { return n; }
    
    inline float set_mm_prob(uint8_t insQual, uint8_t delQual) {
        uint8_t minQual = delQual;
        uint8_t maxQual = insQual;
        if (insQual <= delQual) {
            minQual = insQual;
            maxQual = delQual;
        }
        
        return MAX_QUAL < maxQual 
            ? 1.0f - POW(10.0f, approximateLog10SumLog10(-0.1f * minQual, -0.1f * maxQual))
            : matchToMatchProb[((maxQual * (maxQual + 1)) >> 1) + minQual];
    }
};

// 静态成员定义
template <typename NUMBER>
NUMBER ContextBase<NUMBER>::ph2pr[128];

template <typename NUMBER>
NUMBER ContextBase<NUMBER>::INITIAL_CONSTANT;

template <typename NUMBER>
NUMBER ContextBase<NUMBER>::LOG10_INITIAL_CONSTANT;

template <typename NUMBER>
NUMBER ContextBase<NUMBER>::RESULT_THRESHOLD;

template <typename NUMBER>
bool ContextBase<NUMBER>::staticMembersInitializedFlag = false;

template <typename NUMBER>
NUMBER ContextBase<NUMBER>::jacobianLogTable[JACOBIAN_LOG_TABLE_SIZE];

template <typename NUMBER>
NUMBER ContextBase<NUMBER>::matchToMatchProb[((MAX_QUAL + 1) * (MAX_QUAL + 2)) >> 1];

}  // namespace common
}  // namespace pairhmm

#endif  // PAIRHMM_CONTEXT_H_

