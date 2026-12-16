#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static int fail(const char *message) {
    perror(message);
    return 1;
}

int main(int argc, char **argv) {
    char home[4096];
    ssize_t length = readlink("/proc/self/exe", home, sizeof(home) - 1);
    if (length < 0) return fail("Explorer path");
    if ((size_t)length == sizeof(home) - 1) return 1;
    home[length] = '\0';
    char *slash = strrchr(home, '/');
    if (!slash) return 1;
    *slash = '\0';

    char python[4096], script[4096];
    int python_length = snprintf(python, sizeof(python), "%s/runtime/bin/python3", home);
    int script_length = snprintf(script, sizeof(script), "%s/app/launcher.py", home);
    if (python_length < 0 || (size_t)python_length >= sizeof(python) ||
        script_length < 0 || (size_t)script_length >= sizeof(script)) {
        return 1;
    }

    char **arguments = calloc((size_t)argc + 3, sizeof(*arguments));
    if (!arguments) return fail("Explorer arguments");
    arguments[0] = python;
    arguments[1] = "-IB";
    arguments[2] = script;
    for (int i = 1; i < argc; ++i) arguments[i + 2] = argv[i];
    execv(python, arguments);
    return fail("Bundled Explorer Python");
}
