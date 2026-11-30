#ifndef ROVACA_SIGNAL_EXCEPTHON_H
#define ROVACA_SIGNAL_EXCEPTHON_H

#include <csignal>
#include <cstring>
#include <stdexcept>
#include <unistd.h>

class RovacaSignalException : public std::runtime_error
{
public:
    explicit RovacaSignalException(const std::string& message)
        : std::runtime_error(message)
    {}
};

class RovacaSignalHandler
{
private:
    RovacaSignalHandler() = default;

public:
    static inline void setup_signal_handler()
    {
        std::signal(SIGINT, signal_handler);
        std::signal(SIGTERM, signal_handler);
    }

    static inline void signal_handler(int signal)
    {
        if (signal == SIGINT) {
            static constexpr const char msg[] = "[rovaca] received signal SIGINT, exiting.\n";
            ssize_t ignored = ::write(STDERR_FILENO, msg, sizeof(msg) - 1);
            (void)ignored;
            _exit(128 + SIGINT);
        }
        if (signal == SIGTERM) {
            static constexpr const char msg[] = "[rovaca] received signal SIGTERM, exiting.\n";
            ssize_t ignored = ::write(STDERR_FILENO, msg, sizeof(msg) - 1);
            (void)ignored;
            _exit(128 + SIGTERM);
        }
    }
};

#endif  // Rovaca_SIGNAL_EXCEPTHON_H