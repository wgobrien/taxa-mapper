#include <iostream>
#include <string>
#include <tuple>
#include <sstream>
#include <ranges>
#include <vector>
#include <algorithm>
#include <numeric>
#include <cassert>

struct Node {
    std::unordered_map<char, Node*> children;
};

void dfs(Node* node, const std::string& suffix, std::vector<std::string>& output) {
    for (const auto& [bp, child] : node->children) {
        std::string edge = suffix + bp;
        output.push_back(edge);
        dfs(child, edge, output);
    }
}

void clean(Node* node) {
    for (const auto& [bp, child] : node->children) {
        clean(child); 
    }
    delete node;
}

std::vector<std::string> SuffixTree(std::string Text){
    std::vector<std::string> output;
    Node* root = new Node();

    for (size_t i=0; i<Text.size(); ++i) {
        std::string suffix = Text.substr(i);
        Node* cur = root; // back to root
        for (char bp : suffix) {
            if (cur->children.find(bp) == cur->children.end()) {
                // if bp not in children, add node
                cur->children[bp] = new Node();
            }
            // continue to the child 
            cur = cur->children[bp];
        }
    }
    
    dfs(root, "", output);
    clean(root);
    
    return output;
}
