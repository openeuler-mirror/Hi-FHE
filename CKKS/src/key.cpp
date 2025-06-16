#include "key.h"

Key::Key(uint64_t *ax, uint64_t *bx) : ax(ax), bx(bx) {}

Key::~Key() 
{

}

SwitchKey::SwitchKey(const std::vector<std::vector<std::vector<uint64_t>>> &rax,
    const std::vector<std::vector<std::vector<uint64_t>>> &rbx)
    : rax(rax), rbx(rbx)
{
    
}

SwitchKey::~SwitchKey() {}
